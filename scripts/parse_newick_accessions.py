def parse_newick_accessions(filenames,with_species=False):
    import re;tree_accessions = {}
    for fname in filenames:
        tree_name = fname.split("_")[0].upper();tree_accessions[tree_name] = list()
        with open(fname, "r") as f:
            text = f.read();labels = re.findall(r'[^(),;]+', text)
            for lbl in labels:
                lbl = lbl.strip()
                if not lbl:continue
                lbl = lbl.split(":", 1)[0];lbl = re.sub(r'_{2,}', '__', lbl).strip("_");parts = lbl.split("__")
                if parts==['']:continue
                if len(parts) < 3:continue
                species = parts[0].replace("_", " ");accession = parts[-2].strip();gene_name = parts[-1].strip().strip("gene_name_");accession = re.sub(r'_(\d+)$', r'.\1', accession)
                def split_gene_names(s):
                    parts = s.split("_");genes = [];i = 0
                    while i < len(parts):
                        part = parts[i]
                        if i + 1 < len(parts) and parts[i + 1].isdigit() and len(parts[i + 1]) == 1:
                            genes.append(part + "_" + parts[i + 1]);i += 2
                        else:
                            genes.append(part);i += 1
                    return genes
                if not with_species:tree_accessions[tree_name].append(((accession,split_gene_names(gene_name))))
                else:tree_accessions[tree_name].append(((species,accession,split_gene_names(gene_name))))
    if with_species:tree_accessions={key:sorted(val, key=lambda x: (x[0], x[1])) for key,val in tree_accessions.items()}#x[1].split(".")[0]
    return tree_accessions
tree_files = ["ca20_newick pruned (6.3.2026) rerooted by lineage order.txt", "ca15_newick prunned.txt", "ca4_newick pruned.txt"]
tree_accessions = parse_newick_accessions(tree_files,with_species=1)
