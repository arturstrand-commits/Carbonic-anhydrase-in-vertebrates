def parse_excel_blocks(strand_report_actinopterygii_refseq):
    import re
    block_contents_per_species = dict()

    for row_i, row in strand_report_actinopterygii_refseq.iterrows():
        species = row["Key"]

        text = row["Value"].replace("```\n", "").replace("```", "")

        # split text into blocks
        blocks = re.split(r'(?=^[A-Za-z0-9])', text, flags=re.M)
        blocks = [b.strip() for b in blocks if b.strip()]

        proteins_and_genes_per_block = []
        index_of_block = 0

        for block in blocks:
            lines = [l.strip() for l in block.splitlines() if l.strip()]
            entries = []

            for i in range(0, len(lines), 2):
                protein_line = lines[i]
                gene_line = lines[i + 1]

                tokens = protein_line.split()
                if not tokens:
                    continue

                proteins = tokens[1:] if i == 0 else tokens
                if not proteins:
                    continue

                # split gene line using double spaces
                gene_tokens = gene_line.split("  ")
                parsed_genes = []

                for gt in gene_tokens:
                    gt = re.sub(r'(?<=\S)x\d+\b$', '', gt)

                    m = re.match(r'(\S+?)(?:\((.*?)\))?$', gt)
                    if not m:
                        continue

                    base_gene = m.group(1)
                    alt_genes = m.group(2).split(',') if m.group(2) else []
                    parsed_genes.append([base_gene] + alt_genes)

                # assign proteins to genes column-wise
                for idx, p in enumerate(proteins):
                    # normalize protein accession: remove .digits
                    protein_id = re.sub(r'\.\d+$', '', p)

                    if idx < len(parsed_genes):
                        gene_list = parsed_genes[idx]
                    else:
                        gene_list = parsed_genes[-1]

                    entries.append((protein_id, gene_list))

            index_of_block += 1
            proteins_and_genes_per_block.append([entries, index_of_block])#and , block as the last

        block_contents_per_species[species] = proteins_and_genes_per_block

    return block_contents_per_species
