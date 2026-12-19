imports "project" from "CellRender";

#' Assess the Biosafety of a Single Annotated Strain
#'
#' Reads the \code{metaTraits.csv} phenotype annotation table, the
#' \code{VFDB.csv} virulence factor annotation table and the
#' \code{enzymes.csv} metabolic enzyme annotation table from a strain result
#' folder under the workflow \code{release} directory, obtains the organism
#' scientific name from the \code{builder.gcproj} project file, evaluates the
#' biosafety of the strain from its predicted \code{biosafety level} and
#' virulence factor categories, and writes a Markdown assessment report into
#' the same strain folder.
#'
#' @param strain_dir Character. Path to a single strain result folder inside
#'   the \code{release} directory. The folder must contain
#'   \code{metaTraits.csv}, \code{VFDB.csv} and \code{enzymes.csv}.
#' @param report_file Character or \code{NULL}. Output Markdown report path.
#'   Defaults to \code{file.path(strain_dir, "biosafety_report.md")}.
#'
#' @return A \code{list} summarizing the assessment result, including the
#'   predicted biosafety level, confidence, probability of a higher biosafety
#'   level, raw and filtered virulence factor counts, metabolic enzyme overlap
#'   statistics, risk level, screening decision and the generated report path.
#'   The Markdown report is also written to \code{report_file}.
#'
#' @details
#' The assessment combines the following evidence:
#' \itemize{
#'   \item \strong{Scientific name}: the organism scientific name is read from
#'     the GenBank project file \code{builder.gcproj} via
#'     \code{project::load()} and \code{scientific_name()}.
#'   \item \strong{Biosafety level}: the predicted \code{biosafety level} row
#'     in \code{metaTraits.csv}, together with its confidence and the
#'     probability mass of higher biosafety levels parsed from the model
#'     \code{votes} vector.
#'   \item \strong{Virulence factor and metabolic enzyme overlap}: genes that
#'     are annotated as both virulence factors in \code{VFDB.csv} and
#'     metabolic enzymes in \code{enzymes.csv} (matched by \code{query_id} /
#'     \code{gene_id}) are treated as likely mis-annotated virulence factors.
#'     All VFDB records for these overlapping genes are removed before the
#'     virulence factor assessment.
#'   \item \strong{Virulence factors}: the retained VFDB annotation categories
#'     in \code{VFDB.csv}. \code{Exotoxin}, \code{Effector delivery system},
#'     \code{Invasion} and \code{Immune modulation} are treated as high-risk
#'     virulence factor categories for food and drug functional strain
#'     screening.
#' }
#'
#' @seealso \code{\link{biosafety_overview}}
#'
#' @export
const biosafety_assess_strain = function(strain_dir, report_file = NULL) {
    if (is.null(report_file)) {
        report_file = file.path(strain_dir, "biosafety_report.md");
    }

    let meta_file = file.path(strain_dir, "metaTraits.csv");
    let vfdb_file = file.path(strain_dir, "VFDB.csv");
    let enzyme_file = file.path(strain_dir, "enzymes.csv");

    if (!file.exists(meta_file)) {
        stop(sprintf("metaTraits.csv was not found: %s", meta_file));
    }
    if (!file.exists(vfdb_file)) {
        stop(sprintf("VFDB.csv was not found: %s", vfdb_file));
    }
    if (!file.exists( enzyme_file)) {
        stop(sprintf("enzymes.csv was not found: %s", enzyme_file));
    }

    let strain_id = basename(strain_dir);
    let meta = read.csv(meta_file);
    let vfdb = read.csv(vfdb_file);
    let enzymes = read.csv( enzyme_file);

    # ------------------------------------------------------------------
    # 0. organism scientific name from the GenBank project file
    # ------------------------------------------------------------------
    let proj_file = file.path(strain_dir, "builder.gcproj");
    let species_name = "未知";

    if (file.exists(proj_file)) {
        let proj = project::load(proj_file);
        let tax_name = proj |> scientific_name();

        if (!is.null(tax_name) && length(tax_name) > 0 && tax_name != "") {
            species_name = tax_name;
        }
    }

    let n_meta_traits = as.integer(nrow(meta));
    let n_vf_raw = as.integer(nrow(vfdb));

    let enzyme_gene_ids = unique(enzymes[["gene_id"]]);
    let n_enzyme_genes = as.integer(length(enzyme_gene_ids));

    # ------------------------------------------------------------------
    # 1. biosafety level annotation from metaTraits.csv
    # ------------------------------------------------------------------
    let meta_categories = meta[["category"]];
    let bsl_idx = which(meta_categories == "Safety/Biosafety level");

    if (length(bsl_idx) == 0) {
        stop(sprintf("biosafety level annotation was not found in: %s", meta_file));
    }

    let bsl_row = meta[bsl_idx, ];
    let bsl_label = bsl_row[["predict"]][1];
    let bsl_confidence = bsl_row[["confidence"]][1];
    let bsl_votes = bsl_row[["votes"]][1];

    let bsl_num = 0;
    if (bsl_label == "level 1") { bsl_num = 1; }
    if (bsl_label == "level 2") { bsl_num = 2; }
    if (bsl_label == "level 3") { bsl_num = 3; }
    if (bsl_label == "level 4") { bsl_num = 4; }

    let bsl_risk = "未知";
    if (bsl_num == 1) { bsl_risk = "低风险（BSL-1）"; }
    if (bsl_num == 2) { bsl_risk = "中等风险（BSL-2）"; }
    if (bsl_num == 3 || bsl_num == 4) { bsl_risk = "高风险（BSL-3/4）"; }

    # parse probability distribution from the votes string.
    # the ensemble model stores class labels in ordinal order:
    # No robust majority, level 1, level 2, ...
    let vote_parts = strsplit(bsl_votes, "; ");
    let probs = c();
    if (length(vote_parts) > 0) {
        for (let i in seq(1, length(vote_parts))) {
            probs = c(probs, as.numeric(vote_parts[i]));
        }
    }

    let n_votes = length(probs);
    let vote_labels = c();

    if (n_votes > 0) {
        vote_labels = c("No robust majority");
        if (n_votes > 1) {
            for (let i in seq(2, n_votes)) {
                vote_labels = c(vote_labels, sprintf("level %d", as.integer(i - 1)));
            }
        }
    }

    let p_ge2 = 0;
    let p_ge3 = 0;
    for (let i in seq(1, n_votes)) {
        let lbl = vote_labels[i];
        if (lbl == "level 2") {
            p_ge2 = p_ge2 + probs[i];
        }
        if (lbl == "level 3") {
            p_ge2 = p_ge2 + probs[i];
            p_ge3 = p_ge3 + probs[i];
        }
        if (lbl == "level 4") {
            p_ge2 = p_ge2 + probs[i];
            p_ge3 = p_ge3 + probs[i];
        }
    }

    # ------------------------------------------------------------------
    # 2. remove VFDB records overlapping with metabolic enzymes
    #    (same gene annotated as both virulence factor and enzyme)
    # ------------------------------------------------------------------
    let vf_query_ids = c();
    let vf_id_col = c();
    let vf_cluster_col = c();
    let vf_category_col = c();
    let filtered_vf_ids = c();
    let filtered_clusters = c();
    let filtered_queries = c();
    let vf_categories = c();

    let n_vf_raw_genes = 0;
    let n_overlap_genes = 0;
    let n_overlap_rows = 0;
    let kept_vf_rows = 0;

    if (n_vf_raw > 0) {
        vf_query_ids = vfdb[["query_id"]];
        vf_id_col = vfdb[["vf_id"]];
        vf_cluster_col = vfdb[["vf_cluster"]];
        vf_category_col = vfdb[["category"]];

        let raw_queries = unique(vf_query_ids);
        n_vf_raw_genes = as.integer(length(raw_queries));

        let row_enzyme_match = match(vf_query_ids, enzyme_gene_ids);
        let kept_idx = which(row_enzyme_match == -1);
        let overlap_idx = which(row_enzyme_match != -1);

        kept_vf_rows = as.integer(length(kept_idx));
        n_overlap_rows = as.integer(length(overlap_idx));

        let overlap_queries = unique(vf_query_ids[overlap_idx]);
        n_overlap_genes = as.integer(length(overlap_queries));

        vf_categories = vf_category_col[kept_idx];
        filtered_vf_ids = vf_id_col[kept_idx];
        filtered_clusters = vf_cluster_col[kept_idx];
        filtered_queries = vf_query_ids[kept_idx];
    }

    # effective VFDB rows used for the subsequent assessment
    let n_vf_rows = kept_vf_rows;
    let n_vf_unique = 0;
    let n_vf_clusters = 0;
    let n_query_genes = 0;

    if (n_vf_rows > 0) {
        n_vf_unique = as.integer(length(unique(filtered_vf_ids)));
        n_query_genes = as.integer(length(unique(filtered_queries)));

        let cluster_ids = unique(filtered_clusters);
        for (let cid in cluster_ids) {
            if (cid != "") {
                n_vf_clusters = as.integer(n_vf_clusters + 1);
            }
        }
    }

    let overlap_pct = 0;
    if (n_vf_raw > 0) {
        overlap_pct = n_overlap_rows / n_vf_raw * 100;
    }

    # ------------------------------------------------------------------
    # 3. virulence factor category counts on retained VFDB records
    # ------------------------------------------------------------------
    let high_risk_categories = c(
        "Exotoxin",
        "Effector delivery system",
        "Invasion",
        "Immune modulation"
    );
    let medium_risk_categories = c(
        "Adherence",
        "Biofilm",
        "Motility",
        "Stress survival",
        "Regulation",
        "Antimicrobial activity/Competitive advantage"
    );
    let low_risk_categories = c(
        "Enzyme",
        "Nutritional/Metabolic factor",
        "Post-translational modification",
        "Others"
    );

    let high_risk_hits = 0;
    let high_risk_items = c();
    let table_lines = c();
    let covered_hits = 0;

    for (let cat in high_risk_categories) {
        let n = 0;
        if (n_vf_rows > 0) {
            n = as.integer(sum(vf_categories == cat));
        }
        covered_hits = as.integer(covered_hits + n);
        high_risk_hits = as.integer(high_risk_hits + n);

        let pct = 0;
        if (n_vf_rows > 0) {
            pct = n / n_vf_rows * 100;
        }

        table_lines = c(table_lines, sprintf("| %s | 高风险 | %d | %.2f%% |", cat, n, pct));

        if (n > 0) {
            high_risk_items = c(high_risk_items, sprintf("%s (%d)", cat, n));
        }
    }

    for (let cat in medium_risk_categories) {
        let n = 0;
        if (n_vf_rows > 0) {
            n = as.integer(sum(vf_categories == cat));
        }
        covered_hits = as.integer(covered_hits + n);

        let pct = 0;
        if (n_vf_rows > 0) {
            pct = n / n_vf_rows * 100;
        }

        table_lines = c(table_lines, sprintf("| %s | 中风险 | %d | %.2f%% |", cat, n, pct));
    }

    for (let cat in low_risk_categories) {
        let n = 0;
        if (n_vf_rows > 0) {
            n = as.integer(sum(vf_categories == cat));
        }
        covered_hits = as.integer(covered_hits + n);

        let pct = 0;
        if (n_vf_rows > 0) {
            pct = n / n_vf_rows * 100;
        }

        table_lines = c(table_lines, sprintf("| %s | 低/其他 | %d | %.2f%% |", cat, n, pct));
    }

    let n_unclassified = 0;
    if (n_vf_rows > 0) {
        n_unclassified = as.integer(sum(vf_categories == ""));
    }
    covered_hits = covered_hits + n_unclassified;

    let unclassified_pct = 0;
    if (n_vf_rows > 0) {
        unclassified_pct = n_unclassified / n_vf_rows * 100;
    }
    table_lines = c(
        table_lines,
        sprintf("| 未分类（Unclassified） | 未分类 | %d | %.2f%% |", n_unclassified, unclassified_pct)
    );

    let residual_hits = as.integer(n_vf_rows - covered_hits);
    if (residual_hits > 0) {
        let residual_pct = residual_hits / n_vf_rows * 100;
        table_lines = c(
            table_lines,
            sprintf("| 其他未列出类别 | 待评估 | %d | %.2f%% |", residual_hits, residual_pct)
        );
    }

    let high_risk_text = "无";
    if (length(high_risk_items) > 0) {
        high_risk_text = "";
        for (let i in seq(1, length(high_risk_items))) {
            if (i > 1) {
                high_risk_text = paste0(high_risk_text, "、");
            }
            high_risk_text = paste0(high_risk_text, high_risk_items[i]);
        }
    }

    # ------------------------------------------------------------------
    # 4. integrated screening decision
    # ------------------------------------------------------------------
    let risk_level = "低风险";
    let decision = "通过";
    let recommendation = "预测为 BSL-1 且未检出高风险毒力因子类别，符合生物安全初筛要求；建议在后续开发中继续开展合规性验证。";

    if (bsl_num == 0) {
        risk_level = "未知";
        decision = "无法判定";
        recommendation = "未获得有效的 biosafety level 注释结果，需补充评估。";
    }
    if (bsl_num == 2) {
        risk_level = "中等风险";
        decision = "不通过";
        recommendation = "预测生物安全等级为 BSL-2，不建议直接用于食品或药物用功能菌株开发。";
    }
    if (bsl_num == 3 || bsl_num == 4) {
        risk_level = "高风险";
        decision = "不通过";
        recommendation = "预测生物安全等级为 BSL-3/4，禁止用于食品或药物用功能菌株开发。";
    }
    if (bsl_num == 1 && high_risk_hits > 0) {
        risk_level = "需关注（潜在风险）";
        decision = "需复核";
        recommendation = "预测为 BSL-1，但剔除代谢酶重叠基因后仍检出高风险毒力因子类别；建议结合实验验证与个案风险评估后，再决定是否用于食品或药物。";
    }

    let uncertainty_note = "";
    if (bsl_num == 1 && (bsl_confidence < 0.8 || p_ge2 >= 0.2)) {
        uncertainty_note = sprintf(
            "BSL-1 预测不确定性较高（置信度 %.4f，P(BSL>=2)=%.2f%%），建议对生物安全等级进行复核。",
            bsl_confidence,
            p_ge2 * 100
        );
    }

    # ------------------------------------------------------------------
    # 5. write Markdown report into the strain folder
    # ------------------------------------------------------------------
    let lines = c();
    lines = c(lines, sprintf("# 菌株生物安全性评估报告：%s", strain_id));
    lines = c(lines, "");
    lines = c(lines, "> 本报告基于虚拟细胞建模流程输出的 `metaTraits.csv`（表型注释）、`VFDB.csv`（毒力因子注释）与 `enzymes.csv`（代谢酶注释）自动生成。");
    lines = c(lines, "> 评估结果仅作为生物安全初筛与风险评估参考，不能替代实验验证和法规审查。");
    lines = c(lines, "");
    lines = c(lines, "## 1. 数据来源");
    lines = c(lines, "");
    lines = c(lines, "| 项目 | 内容 |");
    lines = c(lines, "| --- | --- |");
    lines = c(lines, sprintf("| 菌株编号 | %s |", strain_id));
    lines = c(lines, sprintf("| 物种学名 | %s |", species_name));
    lines = c(lines, sprintf("| 结果目录 | %s |", strain_dir));
    lines = c(lines, sprintf("| 表型注释记录数（metaTraits.csv） | %d |", n_meta_traits));
    lines = c(lines, sprintf("| 毒力因子注释记录数（VFDB.csv，原始） | %d |", n_vf_raw));
    lines = c(lines, sprintf("| 代谢酶注释基因数（enzymes.csv） | %d |", n_enzyme_genes));
    lines = c(lines, "");
    lines = c(lines, "## 2. 生物安全等级（Biosafety level）评估");
    lines = c(lines, "");
    lines = c(lines, sprintf("- 预测生物安全等级：**%s**", bsl_label));
    lines = c(lines, sprintf("- 预测置信度：**%.4f**", bsl_confidence));
    lines = c(lines, sprintf("- 预测等级风险：**%s**", bsl_risk));
    lines = c(lines, sprintf("- 高风险等级累积概率：P(BSL>=2) = **%.2f%%**，P(BSL>=3) = **%.2f%%**", p_ge2 * 100, p_ge3 * 100));
    lines = c(lines, "");
    lines = c(lines, "| 类别标签 | 概率 |");
    lines = c(lines, "| --- | ---: |");

    for (let i in seq(1, n_votes)) {
        lines = c(lines, sprintf("| %s | %.2f%% |", vote_labels[i], probs[i] * 100));
    }

    lines = c(lines, "");
    lines = c(lines, "> 注：`votes` 概率向量按模型类别标签顺序（`No robust majority`、`level 1`、`level 2` ...）解析。");
    if (uncertainty_note != "") {
        lines = c(lines, sprintf("> 注意：%s", uncertainty_note));
    }
    lines = c(lines, "");
    lines = c(lines, "## 3. 毒力因子与代谢酶注释重叠性过滤");
    lines = c(lines, "");
    lines = c(lines, "> 若同一基因同时被注释为毒力因子与代谢酶，则该基因更可能是被错误注释为毒力因子；评估前将这些重叠基因对应的 VFDB 记录全部剔除，仅基于剩余无重叠的毒力因子进行后续评估。");
    lines = c(lines, "");
    lines = c(lines, "| 指标 | 数量 |");
    lines = c(lines, "| --- | ---: |");
    lines = c(lines, sprintf("| 代谢酶注释基因数（enzymes.csv） | %d |", n_enzyme_genes));
    lines = c(lines, sprintf("| 原始 VFDB 命中记录数（VFDB.csv） | %d |", n_vf_raw));
    lines = c(lines, sprintf("| 原始 VFDB 涉及基因数 | %d |", n_vf_raw_genes));
    lines = c(lines, sprintf("| 与代谢酶重叠的基因数（被剔除） | %d |", n_overlap_genes));
    lines = c(lines, sprintf("| 因重叠剔除的 VFDB 命中记录数 | %d |", n_overlap_rows));
    lines = c(lines, sprintf("| 剔除重叠后保留的 VFDB 命中记录数 | %d |", n_vf_rows));
    lines = c(lines, sprintf("| 剔除重叠后保留的基因数 | %d |", n_query_genes));
    lines = c(lines, sprintf("| 剔除重叠后保留的唯一毒力因子（vf_id）数 | %d |", n_vf_unique));
    lines = c(lines, sprintf("| 按记录计算的剔除比例 | %.2f%% |", overlap_pct));
    lines = c(lines, "");
    lines = c(lines, "## 4. 毒力因子（VFDB）注释分析（剔除重叠基因后）");
    lines = c(lines, "");
    lines = c(lines, sprintf("- 有效 VFDB 注释命中记录数：**%d**", n_vf_rows));
    lines = c(lines, sprintf("- 有效毒力因子中唯一毒力因子（vf_id）数量：**%d**", n_vf_unique));
    lines = c(lines, sprintf("- 有效毒力因子中唯一毒力因子簇（vf_cluster）数量：**%d**", n_vf_clusters));
    lines = c(lines, sprintf("- 有效毒力因子涉及查询基因（query_id）数量：**%d**", n_query_genes));
    lines = c(lines, sprintf("- 有效毒力因子中高风险类别命中数：**%d**", high_risk_hits));
    lines = c(lines, sprintf("- 检出的高风险毒力因子类别：**%s**", high_risk_text));
    lines = c(lines, "");
    lines = c(lines, "### 有效毒力因子类别分布");
    lines = c(lines, "");
    lines = c(lines, "| 类别 | 风险分级 | 命中数 | 占比 |");
    lines = c(lines, "| --- | --- | ---: | ---: |");
    for (let row in table_lines) {
        lines = c(lines, row);
    }
    lines = c(lines, "");
    lines = c(lines, "## 5. 综合生物安全性评估");
    lines = c(lines, "");
    lines = c(lines, sprintf("- 风险等级：**%s**", risk_level));
    lines = c(lines, sprintf("- 筛选结论：**%s**", decision));
    lines = c(lines, sprintf("- 评估建议：%s", recommendation));
    if (uncertainty_note != "") {
        lines = c(lines, sprintf("- 补充说明：%s", uncertainty_note));
    }
    lines = c(lines, "");
    lines = c(lines, "---");
    lines = c(lines, "本报告由 CellRender 流程自动生成。");

    writeLines(lines, con = report_file);
    print(sprintf("[biosafety] %s: %s / %s (VFDB kept %d/%d rows, overlap %d genes) -> %s", strain_id, decision, risk_level, n_vf_rows, n_vf_raw, n_overlap_genes, report_file));

    let summary = list(
        strain_id = strain_id,
        scientific_name = species_name,
        bsl_label = bsl_label,
        bsl_confidence = bsl_confidence,
        p_ge2 = p_ge2,
        bsl_risk = bsl_risk,
        enzyme_genes = n_enzyme_genes,
        vf_raw_total = n_vf_raw,
        vf_raw_genes = n_vf_raw_genes,
        overlap_genes = n_overlap_genes,
        overlap_vf_rows = n_overlap_rows,
        vf_total = n_vf_rows,
        vf_genes = n_query_genes,
        vf_unique = n_vf_unique,
        high_risk_hits = high_risk_hits,
        high_risk_text = high_risk_text,
        risk_level = risk_level,
        decision = decision,
        recommendation = recommendation,
        report_file = report_file
    );

    return(summary);
}

#' Generate a Cohort Biosafety Overview Report
#'
#' Iterates over all strain result folders inside the workflow
#' \code{release} directory, calls \code{\link{biosafety_assess_strain}} for
#' each strain, and writes a Markdown overview report summarizing the
#' biosafety screening results of the whole annotated bacterial cohort and the
#' organism scientific name of each strain obtained from \code{builder.gcproj}.
#' The virulence factor assessment in each strain already excludes genes that
#' overlap with the metabolic enzyme annotation in \code{enzymes.csv}.
#'
#' @param release_dir Character. Path to the workflow \code{release}
#'   directory, which contains one sub-folder per annotated strain.
#' @param report_file Character or \code{NULL}. Output overview Markdown
#'   report path. Defaults to
#'   \code{file.path(release_dir, "biosafety_overview.md")}.
#'
#' @return A \code{list} summarizing the cohort screening counts and the
#'   generated overview report path. Each strain folder also receives its
#'   own \code{biosafety_report.md} through
#'   \code{\link{biosafety_assess_strain}}.
#'
#' @seealso \code{\link{biosafety_assess_strain}}
#'
#' @export
const biosafety_overview = function(release_dir, report_file = NULL) {
    if (!dir.exists(release_dir)) {
        stop(sprintf("release directory was not found: %s", release_dir));
    }

    if (is.null(report_file)) {
        report_file = file.path(release_dir, "biosafety_overview.md");
    }

    let strain_dirs = list.dirs(release_dir, recursive = FALSE, fullNames = TRUE);
    let n_strain_dirs = as.integer(length(strain_dirs));

    let n_assessed = 0;
    let n_pass = 0;
    let n_review = 0;
    let n_fail = 0;
    let n_unknown = 0;
    let skipped = c();
    let summary_rows = c();
    let detail_lines = c();

    for (let d in strain_dirs) {
        let meta_file = file.path(d, "metaTraits.csv");
        let vfdb_file = file.path(d, "VFDB.csv");
        let enzyme_file = file.path(d, "enzymes.csv");

        if (!file.exists(meta_file) || !file.exists(vfdb_file) || !file.exists(enzyme_file)) {
            skipped = c(skipped, basename(d));
        } else {
            let res = biosafety_assess_strain(d);

            n_assessed = as.integer(n_assessed + 1);

            if (res$decision == "通过") { n_pass = as.integer(n_pass + 1); }
            if (res$decision == "需复核") { n_review = as.integer(n_review + 1); }
            if (res$decision == "不通过") { n_fail = as.integer(n_fail + 1); }
            if (res$decision == "无法判定") { n_unknown = as.integer(n_unknown + 1); }

            let row = sprintf(
                "| %s | %s | %s | %.4f | %.2f%% | %d | %d | %d | %d | %d | %s | %s |",
                res$strain_id,
                res$scientific_name,
                res$bsl_label,
                res$bsl_confidence,
                res$p_ge2 * 100,
                res$vf_raw_total,
                res$overlap_vf_rows,
                res$vf_total,
                res$vf_unique,
                res$high_risk_hits,
                res$decision,
                res$risk_level
            );
            summary_rows = c(summary_rows, row);

            let detail = sprintf(
                "- **%s**（物种学名：*%s*）：筛选结论 **%s**（%s）；BSL 预测 `%s`（置信度 %.4f，P(BSL>=2)=%.2f%%）；VFDB 原始命中 %d 条，与代谢酶重叠剔除 %d 条（%d 个基因），保留有效 VFDB %d 条（%d 个唯一 VF），高风险类别：%s。详细报告：`%s/biosafety_report.md`",
                res$strain_id,
                res$scientific_name,
                res$decision,
                res$risk_level,
                res$bsl_label,
                res$bsl_confidence,
                res$p_ge2 * 100,
                res$vf_raw_total,
                res$overlap_vf_rows,
                res$overlap_genes,
                res$vf_total,
                res$vf_unique,
                res$high_risk_text,
                res$strain_id
            );
            detail_lines = c(detail_lines, detail);
        }
    }

    let overall_summary = "";
    let overall_advice = "";

    if (n_assessed == 0) {
        overall_summary = "未找到可评估的菌株结果目录。";
        overall_advice = "请检查 release 目录下是否存在包含 `metaTraits.csv`、`VFDB.csv` 与 `enzymes.csv` 的菌株结果子文件夹。";
    } else {
        overall_summary = sprintf(
            "共评估 %d 株菌株：通过 %d 株，需复核 %d 株，不通过 %d 株，无法判定 %d 株。",
            n_assessed,
            n_pass,
            n_review,
            n_fail,
            n_unknown
        );

        if (n_fail > 0) {
            overall_advice = "存在预测生物安全等级高于 BSL-1 的菌株，不建议将该菌群直接用于食品或药物用功能菌株开发；建议剔除不通过菌株并对其他菌株单独评估。";
        } else {
            if (n_review > 0) {
                overall_advice = "所有菌株的预测生物安全等级均为 BSL-1，但剔除代谢酶重叠基因后部分菌株仍检出高风险毒力因子类别；建议对需复核菌株进一步开展毒力实验验证和个案风险评估后，再决定是否用于食品或药物开发。";
            } else {
                if (n_pass > 0) {
                    overall_advice = "菌群整体符合生物安全初筛要求，可用于后续功能菌株开发评估（仍需合规验证）。";
                } else {
                    overall_advice = "未获得有效的 biosafety level 注释结果，无法给出总体建议。";
                }
            }
        }
    }

    let lines = c();
    lines = c(lines, "# 菌群生物安全性总览报告");
    lines = c(lines, "");
    lines = c(lines, "> 本报告汇总了 `release` 目录下各菌株结果文件夹的生物安全性评估结果，由 `biosafety_overview` 依次调用单菌株评估流程自动生成。");
    lines = c(lines, "> 评估基于流程注释结果（`metaTraits.csv`、`VFDB.csv` 与 `enzymes.csv`）进行，仅作为生物安全初筛参考，不能替代实验验证与法规审查。");
    lines = c(lines, "");
    lines = c(lines, "## 1. 评估概况");
    lines = c(lines, "");
    lines = c(lines, sprintf("- release 目录：`%s`", release_dir));
    lines = c(lines, sprintf("- 菌株结果子文件夹总数：**%d**", n_strain_dirs));
    lines = c(lines, sprintf("- 已完成评估菌株数：**%d**", n_assessed));
    lines = c(lines, sprintf("- 跳过（缺少注释表）文件夹数：**%d**", as.integer(length(skipped))));
    lines = c(lines, sprintf("- 筛选结论统计：通过 **%d** 株，需复核 **%d** 株，不通过 **%d** 株，无法判定 **%d** 株", n_pass, n_review, n_fail, n_unknown));
    lines = c(lines, "");
    lines = c(lines, "## 2. 各菌株生物安全性评估汇总");
    lines = c(lines, "");
    lines = c(lines, "| 菌株 | 物种学名 | BSL 预测 | 置信度 | P(BSL>=2) | VFDB 原始命中 | 重叠剔除 | 有效 VF 命中 | 有效唯一 VF | 高风险 VF 命中 | 筛选结论 | 风险等级 |");
    lines = c(lines, "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |");
    for (let row in summary_rows) {
        lines = c(lines, row);
    }
    lines = c(lines, "");
    lines = c(lines, "### 各菌株评估要点");
    lines = c(lines, "");
    for (let detail in detail_lines) {
        lines = c(lines, detail);
    }
    if (as.integer(length(skipped)) > 0) {
        lines = c(lines, "");
        lines = c(lines, sprintf("- 跳过的文件夹（缺少 `metaTraits.csv`、`VFDB.csv` 或 `enzymes.csv`）：%s", paste0(skipped, collapse = "、")));
    }
    lines = c(lines, "");
    lines = c(lines, "## 3. 菌群整体生物安全性评估");
    lines = c(lines, "");
    lines = c(lines, sprintf("- 总体结果：%s", overall_summary));
    lines = c(lines, sprintf("- 总体建议：%s", overall_advice));
    lines = c(lines, "");
    lines = c(lines, "> 说明：毒力因子评估前已剔除与 `enzymes.csv` 代谢酶注释重叠的基因（同一基因同时注释为毒力因子与代谢酶时视为毒力因子误注释）；高风险毒力因子类别定义为 `Exotoxin`、`Effector delivery system`、`Invasion` 与 `Immune modulation`。详细分级依据见各菌株文件夹中的 `biosafety_report.md`。");
    lines = c(lines, "");
    lines = c(lines, "---");
    lines = c(lines, "本报告由 CellRender 流程自动生成。");

    writeLines(lines, con = report_file);
    print(sprintf("[biosafety] overview: %d strains assessed, %d passed, %d review, %d failed -> %s", n_assessed, n_pass, n_review, n_fail, report_file));

    let summary = list(
        release_dir = release_dir,
        report_file = report_file,
        strains = n_assessed,
        passed = n_pass,
        reviewed = n_review,
        failed = n_fail,
        unknown = n_unknown,
        skipped = skipped
    );

    return(summary);
}
