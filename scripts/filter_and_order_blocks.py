def filter_and_order_blocks(block_contents_per_species, tree_accessions):
    import re
    filtered_ordered = {}

    for species, blocks in block_contents_per_species.items():
        remaining_blocks=[]
        remaining_blocks_CA4 = []
        remaining_blocks_CA20 = []
        remaining_blocks_CA15 = []

        #in this current species there are several blocks
        blocks_about_CA4=[]
        blocks_about_CA20=[]
        blocks_about_CA15=[]
        for block_entries, block_idx in blocks:#and the last part , block_str
            # extract protein names without suffixes
            clean=lambda s:re.sub(r'\.\d{1,2}$', '', s)#remove suffix consisting of a dot and one or two digits
            CA4_accessions=\
            [clean(protein_gene[0]) for protein_gene in tree_accessions['CA4']]
            CA20_accessions=\
            [clean(protein_gene[0]) for protein_gene in tree_accessions['CA20']]
            CA15_accessions=\
            [clean(protein_gene[0]) for protein_gene in tree_accessions['CA15']]

            #print("CA4_accessions[:20]",CA4_accessions[:20])

            #print("comparison is done against Accessions:",[block_entry[0] for block_entry in block_entries])

            if any([block_entry[0] in CA4_accessions for block_entry in block_entries]):
                remaining_blocks_CA4.append((block_entries, block_idx))#and additional , block_str
                blocks_about_CA4.append(block_idx)
                #print("I am adding block",block_idx,"only to","remaining_blocks_CA4")
            if any([block_entry[0] in CA20_accessions for block_entry in block_entries])\
            and(not block_idx in blocks_about_CA4):
                remaining_blocks_CA20.append((block_entries, block_idx))#and additional , block_str
                blocks_about_CA20.append(block_idx)
                #print("I am adding block",block_idx,"only to","remaining_blocks_CA20")
            if any([block_entry[0] in CA15_accessions for block_entry in block_entries])\
            and(not block_idx in blocks_about_CA4)and(not block_idx in blocks_about_CA20):
                remaining_blocks_CA15.append((block_entries, block_idx))#and additional , block_str
                blocks_about_CA15.append(block_idx)
                #print("I am adding block",block_idx,"only to","remaining_blocks_CA15")
        remaining_blocks=remaining_blocks_CA4+remaining_blocks_CA20+remaining_blocks_CA15
        # final structure: entries + block_idx + block_str
        final_blocks = []
        for entries, block_idx in remaining_blocks:#and the last part , block_str
            final_blocks.append(entries + [block_idx])#and the last part , block_str

        filtered_ordered[species] = final_blocks

    return filtered_ordered
