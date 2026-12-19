# probe R# csv reading behavior

let strain_dir = "N:/GMNDesigner/Acetoin/models_test-20261219_predict/release/AP007281";
let meta = read.csv(file.path(strain_dir, "metaTraits.csv"));
let vfdb = read.csv(file.path(strain_dir, "VFDB.csv"));

print("[meta] colnames:");
print(colnames(meta));
print("[meta] nrow:");
print(nrow(meta));
print("[meta] head:");
print(head(meta, 3));

print("[vfdb] colnames:");
print(colnames(vfdb));
print("[vfdb] nrow:");
print(nrow(vfdb));
print("[vfdb] head:");
print(head(vfdb, 3));

print("[meta] category column:");
let cats = meta[["category"]];
print(length(cats));
print(head(cats, 5));

print("[meta] safety rows:");
let safe_idx = which(cats == "Safety/Biosafety level");
print(safe_idx);
let safe = meta[safe_idx, ];
print(safe);
print(safe[["predict"]]);
print(safe[["confidence"]]);
print(safe[["votes"]]);

print("[vfdb] category column:");
let vcats = vfdb[["category"]];
print(length(vcats));
print(unique(vcats));
print(table(vcats));
