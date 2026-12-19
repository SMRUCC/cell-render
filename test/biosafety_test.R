# ============================================================
# cell-render 菌株生物安全性评估函数测试
#
# 目的：验证 R/tools/biosafety.R 中新增的两个 R# 函数：
#   1. biosafety_assess_strain(strain_dir, report_file = NULL)
#      读取单个菌株结果文件夹中的 metaTraits.csv、VFDB.csv 与 enzymes.csv，
#      从 builder.gcproj 获取物种学名；先剔除同时被注释为毒力因子与代谢酶的
#      重叠基因对应的 VFDB 记录，再基于 biosafety level 注释与剩余有效毒力因子
#      类别完成生物安全性评估，并在该菌株文件夹中生成 biosafety_report.md。
#   2. biosafety_overview(release_dir, report_file = NULL)
#      依次调用 biosafety_assess_strain 评估 release 下的每个菌株，
#      汇总物种学名与各项评估指标，并在 release 目录生成 biosafety_overview.md 总览报告。
#
# 涉及的 API：
#   read.csv / which / nrow / unique / match / sum / strsplit / sprintf /
#   writeLines / list.dirs / file.exists
#   CellRender::biosafety_assess_strain
#   CellRender::biosafety_overview
#
# 运行：
#   cd G:\GCModeller\src\R-sharp\App\net10.0
#   & ".\R#.exe" "G:\cell-render\test\biosafety_test.R" --attach "G:\cell-render;G:\GCModeller" --debug=none
#
# 前置：仅修改了 R/ 下的 R# 脚本，无需重新编译 .NET 程序集；
#       确认 --attach 指向 G:\cell-render 与 G:\GCModeller 包根目录。
# ============================================================

imports "DebugAudit" from "devkit";

let release_dir = "N:/GMNDesigner/Acetoin/models_test-20261219_predict/release";
let strain_dir = file.path(release_dir, "AP007281");
let expected_strains = c("AP007281", "AP011121", "CP073066", "LS483405", "NZ_AP012544", "NZ_CP034099");
let report = "G:/cell-render/test/biosafety_test_report.txt";
let audit_report = "G:/cell-render/test/biosafety_test_report.json";
let lines = c("[cell-render biosafety assessment test]");

DebugAudit::reset();

print("[STEP] 1/4 assess one strain with biosafety_assess_strain");
let strain_result = biosafety_assess_strain(strain_dir);
print(strain_result);

DebugAudit::capture(strain_result);
DebugAudit::mark("strain.id", strain_result$strain_id);
DebugAudit::mark("strain.scientific_name", strain_result$scientific_name);
DebugAudit::mark("strain.bsl", strain_result$bsl_label);
DebugAudit::mark("strain.decision", strain_result$decision);
DebugAudit::mark("strain.high_risk_hits", strain_result$high_risk_hits);

DebugAudit::check(strain_result$strain_id == "AP007281", "strain id should be AP007281");
DebugAudit::check(!is.null(strain_result$scientific_name) && strain_result$scientific_name != "未知" && strain_result$scientific_name != "", "AP007281 should have a scientific name loaded from builder.gcproj");
DebugAudit::check(strain_result$bsl_label == "level 1", "AP007281 should be predicted as level 1");
DebugAudit::check(strain_result$enzyme_genes == 940, "AP007281 enzymes.csv should contain 940 unique enzyme genes");
DebugAudit::check(strain_result$vf_raw_total == 724, "AP007281 VFDB.csv should contain 724 raw records");
DebugAudit::check(strain_result$overlap_genes == 212, "AP007281 should have 212 genes overlapping between VFDB and enzymes");
DebugAudit::check(strain_result$overlap_vf_rows == 622, "AP007281 should remove 622 overlapping VFDB records");
DebugAudit::check(strain_result$vf_total == 102, "AP007281 should retain 102 non-overlapping VFDB records");
DebugAudit::check(strain_result$vf_genes == 48, "AP007281 should retain 48 VF genes after overlap filtering");
DebugAudit::check(strain_result$vf_unique == 88, "AP007281 should retain 88 unique VF ids after overlap filtering");
DebugAudit::check(strain_result$high_risk_hits == 19, "AP007281 should retain 19 high-risk VF hits after overlap filtering");
DebugAudit::check(strain_result$decision == "需复核", "AP007281 should require review because high-risk VF categories are still present after filtering");

let strain_report = strain_result$report_file;
DebugAudit::check(file.exists(strain_report), "strain biosafety report file should exist");

if (!file.exists(strain_report)) {
    stop("[FAIL] step 1: strain biosafety report was not generated");
}

let strain_lines = readLines(strain_report);
print(sprintf("strain report lines: %d", as.integer(length(strain_lines))));
DebugAudit::mark("strain.report.lines", length(strain_lines));
DebugAudit::check(length(strain_lines) > 30, "strain report should contain detailed markdown content");
DebugAudit::check(sum(grep(strain_lines, "菌株生物安全性评估报告：AP007281", fixed = TRUE)) > 0, "strain report title should contain strain id");
DebugAudit::check(sum(grep(strain_lines, sprintf("| 物种学名 | %s |", strain_result$scientific_name), fixed = TRUE)) > 0, "strain report should contain scientific name row");
DebugAudit::check(sum(grep(strain_lines, "Biosafety level", fixed = TRUE)) > 0, "strain report should document biosafety level assessment");
DebugAudit::check(sum(grep(strain_lines, "毒力因子与代谢酶注释重叠性过滤", fixed = TRUE)) > 0, "strain report should contain overlap filtering section");
DebugAudit::check(sum(grep(strain_lines, "| 与代谢酶重叠的基因数（被剔除） | 212 |", fixed = TRUE)) > 0, "strain report should contain overlap gene count 212");
DebugAudit::check(sum(grep(strain_lines, "| 因重叠剔除的 VFDB 命中记录数 | 622 |", fixed = TRUE)) > 0, "strain report should contain removed VFDB row count 622");
DebugAudit::check(sum(grep(strain_lines, "| 剔除重叠后保留的 VFDB 命中记录数 | 102 |", fixed = TRUE)) > 0, "strain report should contain retained VFDB row count 102");
DebugAudit::check(sum(grep(strain_lines, "Exotoxin", fixed = TRUE)) > 0, "strain report should list Exotoxin category");
DebugAudit::check(sum(grep(strain_lines, "| Exotoxin | 高风险 | 7 |", fixed = TRUE)) > 0, "strain report should list filtered Exotoxin count 7");
DebugAudit::check(sum(grep(strain_lines, "level 1", fixed = TRUE)) > 0, "strain report should contain predicted level 1");
DebugAudit::check(sum(grep(strain_lines, "需复核", fixed = TRUE)) > 0, "strain report should contain review decision");

if (DebugAudit::failure_count() != 0) {
    stop("[FAIL] step 1: biosafety_assess_strain assertions failed");
}
lines = c(lines, paste0("[PASS] step 1: biosafety_assess_strain generated ", strain_report));

print("[STEP] 2/4 generate overview report with biosafety_overview");
let overview_result = biosafety_overview(release_dir);
print(overview_result);

DebugAudit::capture(overview_result);
DebugAudit::mark("overview.strains", overview_result$strains);
DebugAudit::mark("overview.reviewed", overview_result$reviewed);
DebugAudit::mark("overview.report", overview_result$report_file);

DebugAudit::check(overview_result$strains == 6, "overview should assess 6 strains");
DebugAudit::check(overview_result$reviewed == 6, "all 6 strains should be marked as requiring review");
DebugAudit::check(overview_result$passed == 0, "no strain should pass the strict VF screening");
DebugAudit::check(overview_result$failed == 0, "no strain should be predicted above BSL-1");
DebugAudit::check(length(overview_result$skipped) == 0, "no strain folder should be skipped");

let overview_report = overview_result$report_file;
DebugAudit::check(file.exists(overview_report), "overview report file should exist");

if (!file.exists(overview_report)) {
    stop("[FAIL] step 2: biosafety overview report was not generated");
}

let overview_lines = readLines(overview_report);
print(sprintf("overview report lines: %d", as.integer(length(overview_lines))));
DebugAudit::mark("overview.report.lines", length(overview_lines));
DebugAudit::check(length(overview_lines) > 25, "overview report should contain detailed markdown content");
DebugAudit::check(sum(grep(overview_lines, "# 菌群生物安全性总览报告", fixed = TRUE)) > 0, "overview report title should exist");
DebugAudit::check(sum(grep(overview_lines, "各菌株生物安全性评估汇总", fixed = TRUE)) > 0, "overview report should contain summary table section");
DebugAudit::check(sum(grep(overview_lines, "共评估 6 株菌株：通过 0 株，需复核 6 株，不通过 0 株，无法判定 0 株", fixed = TRUE)) > 0, "overview report should contain aggregate screening counts");
let expected_overview_row = sprintf(
    "| AP007281 | %s | level 1 | 0.8101 | 15.44%% | 724 | 622 | 102 | 88 | 19 | 需复核 | 需关注（潜在风险） |",
    strain_result$scientific_name
);
DebugAudit::check(sum(grep(overview_lines, expected_overview_row, fixed = TRUE)) > 0, "overview report should contain filtered AP007281 summary row with scientific name");

for (let sid in expected_strains) {
    let one_report = file.path(release_dir, sid, "biosafety_report.md");
    let in_overview = sum(grep(overview_lines, sid, fixed = TRUE));

    DebugAudit::check(file.exists(one_report), paste0("per-strain report should exist for ", sid));
    DebugAudit::check(in_overview > 0, paste0("overview should mention strain ", sid));
}

if (DebugAudit::failure_count() != 0) {
    stop("[FAIL] step 2: biosafety_overview assertions failed");
}
lines = c(lines, paste0("[PASS] step 2: biosafety_overview generated ", overview_report));

print("[STEP] 3/4 verify per-strain report count and vaccine-risk categories");
let generated = 0;
let high_risk_category_present = c();
for (let sid in expected_strains) {
    let one_report = file.path(release_dir, sid, "biosafety_report.md");
    if (file.exists(one_report)) {
        generated = as.integer(generated + 1);
    }
    let one_lines = readLines(one_report);
    if (sum(grep(one_lines, "毒力因子与代谢酶注释重叠性过滤", fixed = TRUE)) > 0 && sum(grep(one_lines, "Exotoxin", fixed = TRUE)) > 0) {
        high_risk_category_present = c(high_risk_category_present, sid);
    }
}
DebugAudit::mark("reports.generated", generated);
DebugAudit::mark("strains.with.exotoxin", length(high_risk_category_present));
DebugAudit::check(generated == 6, "6 per-strain biosafety reports should be generated");
DebugAudit::check(length(high_risk_category_present) == 6, "all 6 strain reports should list Exotoxin category");

if (generated != 6) {
    stop("[FAIL] step 3: not all per-strain reports were generated");
}
lines = c(lines, paste0("[PASS] step 3: generated ", generated, " per-strain biosafety reports"));

print("[STEP] 4/4 save test audit report");
DebugAudit::save_report(audit_report);
print(DebugAudit::dump());

let failures = DebugAudit::failure_count();
DebugAudit::mark("audit.failures", failures);
if (failures != 0) {
    stop("[FAIL] unexpected DebugAudit failures");
}

lines = c(lines, "[PASS] all checks passed");
writeLines(lines, con = report);

print("[PASS] all checks passed");
print(paste0("[PASS] report: ", report));
print(paste0("[PASS] audit: ", audit_report));
