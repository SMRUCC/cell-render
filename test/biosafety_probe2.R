# probe R# string/numeric/list operations

let strain_dir = "N:/GMNDesigner/Acetoin/models_test-20261219_predict/release/AP007281";
let release_dir = "N:/GMNDesigner/Acetoin/models_test-20261219_predict/release";
let meta = read.csv(file.path(strain_dir, "metaTraits.csv"));
let vfdb = read.csv(file.path(strain_dir, "VFDB.csv"));

let cats = meta[["category"]];
let safe_idx = which(cats == "Safety/Biosafety level");
let safe = meta[safe_idx, ];
let bsl = safe[["predict"]][1];
let conf = safe[["confidence"]][1];
let votes = safe[["votes"]][1];
print(bsl);
print(conf);
print(votes);
print(sprintf("conf=%.4f", conf));
print(round(conf, 4));
print(sprintf("id=%s, n=%d, f=%.2f", "AP007281", 10, 0.1234));

let probs = strsplit(votes, "; ");
print(length(probs));
print(probs);
print(as.numeric(probs[1]));
print(as.numeric(probs[4]));

let vcats = vfdb[["category"]];
print(sum(vcats == "Exotoxin"));
print(sum(vcats == ""));
print(length(unique(vfdb[["vf_id"]])));
print(length(unique(vfdb[["query_id"]])));

let dirs = list.dirs(release_dir, recursive = FALSE, fullNames = TRUE);
print(dirs);
print(length(dirs));
for(let d in dirs) {
    print(paste0("dir: ", basename(d)));
}

let txt = "hello";
let lines = c("# title", "");
lines = c(lines, paste0("- ", txt, ": ", conf));
writeLines(lines, con = file.path("G:/cell-render/test", "biosafety_probe_out.md"));
print("wrote");
