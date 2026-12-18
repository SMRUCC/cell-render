# ============================================================
# cell-render Pfam GO annotation workflow test
#
# 目的：验证在 cell-render 注释流程中基于 Pfam.csv 完成 GO 注释，并写入
#       虚拟细胞模型 XML 的 protein.goTerms 字段。
#   - annotate_pfam_go 读取 Pfam.csv，调用 go.annotation::pfam2go，
#     再通过 workflow::set_go_annotation 写入项目 GeneTable.GO
#   - make_go_annotation 作为 WorkflowRender app 模块执行
#   - compile_model 将 GeneTable.GO 写入模型 XML 的 protein/goTerms
#
# 运行：
#   cd G:\GCModeller\src\R-sharp\App\net10.0
#   & ".\R#.exe" "G:\cell-render\test\go_annotation_test.R" --attach "G:\cell-render;G:\GCModeller" --debug=none
#
# 前置：
#   dotnet build "G:\cell-render\src\CellRender.sln" -c Rsharp_app_release -p:Platform=x64
# ============================================================

imports "project" from "CellRender";
imports "workflow" from "CellRender";
imports "DebugAudit" from "devkit";

const run_go_annotation_step = function() {
    WorkflowRender::hook(CellRender::make_go_annotation);
}

let root = "G:/cell-render/test/go_annotation_test";
let proj_file = file.path(root, "release", "NZ_AP012544", "builder.gcproj");
let model_xml = file.path(root, "output", "model.xml");
let pfam2go_file = "G:/GCModeller/data/pfam/pfam2go.txt";
let localdb = "G:/etc/r_env/library/CellRender/data";
let report = "G:/cell-render/test/go_annotation_test_report.txt";
let audit_report = "G:/cell-render/test/go_annotation_test_report.json";
let lines = c("[cell-render pfam GO annotation test]");

DebugAudit::reset();

print("[STEP] 1/4 configure WorkflowRender context");
WorkflowRender::init_context(root);
WorkflowRender::set_config(list(
    batch_process = TRUE,
    release = file.path(root, "release"),
    workdir_root = root,
    proj_file = proj_file,
    model_file = model_xml,
    pfam2go = pfam2go_file,
    localdb = localdb,
    enzyme_fuzzy = FALSE,
    gems_library_mode = FALSE,
    vcell_name = NULL,
    diamond = "diamond",
    n_threads = 4,
    builds = c("TRN_network", "Metabolic_network")
));

let proj0 = project::load(proj_file);
DebugAudit::check(workflow::has_go_annotation(proj0) == FALSE,
                  "project should not contain GO annotation before workflow");
lines = c(lines, "[PASS] step 1: workflow context initialized");

print("[STEP] 2/4 run make_go_annotation workflow app");
WorkflowRender::run(registry = run_go_annotation_step);

let proj1 = project::load(proj_file);
let has_go = workflow::has_go_annotation(proj1);
DebugAudit::capture(proj_file);
DebugAudit::check(has_go == TRUE, "project should contain GO annotation after make_go_annotation");
DebugAudit::mark("has_go_annotation", has_go);
if (has_go != TRUE) {
    stop("[FAIL] step 2: GO annotation was not written into the project");
}
lines = c(lines, "[PASS] step 2: make_go_annotation wrote GO terms into project");

print("[STEP] 3/4 compile project into VirtualCell XML");
let registry = workflow::open_datapool(dir = localdb, enzyme_fuzzy = FALSE);
registry = workflow::set_kegg_pathways(
    registry,
    maps = GCModeller::load_kegg_maps(),
    reactions = GCModeller::kegg_reactions()
);

compile_model(proj_file, save_model = model_xml, registry = registry);

DebugAudit::check(file.exists(model_xml), "VirtualCell model.xml should be generated");
if (!file.exists(model_xml)) {
    stop("[FAIL] step 3: model.xml was not generated");
}
lines = c(lines, "[PASS] step 3: compiled VirtualCell XML model");

print("[STEP] 4/4 verify protein GO terms in XML model");
let xml_lines = readLines(model_xml);
let go_flags = grep(xml_lines, "<go>", fixed = TRUE);
let n_go = sum(go_flags);
DebugAudit::mark("model.xml.go_terms", n_go);
DebugAudit::check(n_go == 14813, "model.xml should contain 14813 protein GO terms");
if (n_go != 14813) {
    stop("[FAIL] step 4: unexpected number of <go> elements in model.xml");
}
lines = c(lines, paste0("[PASS] step 4: wrote ", n_go, " protein GO terms into model.xml"));

WorkflowRender::finalize();

DebugAudit::save_report(audit_report);
print(DebugAudit::dump());

if (DebugAudit::failure_count() != 0) {
    stop("[FAIL] unexpected DebugAudit failures");
}

lines = c(lines, "[PASS] all checks passed");
writeLines(lines, con = report);
print("[PASS] all checks passed");
print(paste0("[PASS] report: ", report));
print(paste0("[PASS] audit: ", audit_report));
print(paste0("[PASS] model: ", model_xml));
