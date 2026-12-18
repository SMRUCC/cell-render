imports "go.annotation" from "gokit";

print("probe gokit ok");
print(length(go.annotation::read.pfam2go("G:/GCModeller/data/pfam/pfam2go.txt")));
