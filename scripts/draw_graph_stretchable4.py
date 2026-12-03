#pass 1,2,3,4 5.6.2026
#pass 1,2,3,4 4.6.2026
#working version, save, load do work.
#    fixed - what navagion view position saved that is loaded
#not fixed : moved node moves back if I click stretch or compress
#fixed     : moved node is saved but jumps back once I load
#not fixed : stretched map saved drawing in one position but loads in completely another position.
#has texts on, movable, deletable, editable
#at least with full browser window works
#working version, save, load do work.
#    fixed - what navagion view position saved that is loaded
#not fixed : moved node moves back if I click stretch or compress
#fixed     : moved node is saved but jumps back once I load
#not fixed : stretched map saved drawing in one position but loads in completely another position.
#has texts on, movable, deletable, editable
#at least with full browser window works
def draw_graph_stretchable4(node_html_dict,gene_tree,filename,interactivity,duplication_events,even_shorter,add_synteny_names,
               MARK_SYNTENY_LARGE,o5_dir_path,with_LCA,do_not_display_here,alignment_file,lineage_tree,filename2,filename3,offset=30*30,
                                          lineage_coord_scale=1.0,all_fonts_scale=1.0,debug_o6=False,filename4="",island_reports=False,redraw_all_species_reports=0,o9=0,DATAFRAME_WITH_LINEAGES=None,noncrowding_radius=10,from_scratch=None,original_newick_for_distances=None,islands_reports_xlsx="islands_reports.xlsx",folder_for_png_reports="/temporary"):
    from IPython.display import display, HTML
    import re
    import networkx as nx
    import os

    import pandas as pd

    import networkx as nx

    try:report_df = pd.read_excel(islands_reports_xlsx)
    except:report_df=pd.DataFrame()


    import pandas as pd
    import os


    from PIL import Image, ImageDraw, ImageFont

    

    def text_to_image(text, font_size=28, padding=10, out_path="label.png"):
        font = ImageFont.load_default()  # or use a .ttf if you want control
        
        # estimate size
        dummy = Image.new("RGB", (1, 1))
        draw = ImageDraw.Draw(dummy)
        bbox = draw.textbbox((0, 0), text, font=font)
        
        w = bbox[2] - bbox[0] + 2*padding
        h = bbox[3] - bbox[1] + 2*padding
        
        img = Image.new("RGB", (w, h), "white")
        draw = ImageDraw.Draw(img)
        draw.text((padding, padding), text, fill="black", font=font)
        
        img.save(out_path)
        return w, h

    #the newest newest
    #the newest newest
    def update_plus_minus_col(plus_cols_coord,plus_cols,minus_cols_coord,minus_cols,limit_genes=50,debug=0):
                        from itertools import chain
                        import re
                        
                        #needs 
                        #plus_cols_coord ,  plus_cols 
                        #minus_cols_coord,  minus_cols
                        
                        # Merge all coordinates
                        all_coords = plus_cols_coord + minus_cols_coord
                        
                        # Collect unique start and end points
                        points = sorted(set(chain.from_iterable(all_coords)))
                        
                        # Create consecutive slots
                        slots = [(points[i], points[i+1]) for i in range(len(points)-1)]
                        
                        # Function to extract gene names from HTML
                        def do_not_extract_gene_names_do_nothing(cols):
                            #names = []
                            #for col in cols:
                            #    m = re.search(r"<span class='gene'>\s*(?:<span class='ca20'>)?(\w+)", col)
                            #    if m:
                            #        names.append(m.group(1))
                            #    else:
                            #        names.append("Unknown")
                            return cols#,names
                        plus_names = do_not_extract_gene_names_do_nothing(plus_cols)
                        minus_names = do_not_extract_gene_names_do_nothing(minus_cols)
                        # Function to find genes overlapping a slot
                        def genes_in_slot(slot, gene_coords, gene_names):
                            slot_start, slot_end = slot
                            genes_in_this_slot = []
                            for idx, (start, end) in enumerate(gene_coords):
                                # corrected overlap check
                                if start < slot_end and end > slot_start:
                                    genes_in_this_slot.append(gene_names[idx])
                            return genes_in_this_slot
                        # Map genes to slots
                        slot_info = []
                        for slot in slots:
                            slot_dict = {
                                "slot": slot,
                                "+ genes": genes_in_slot(slot, plus_cols_coord, plus_names),
                                "- genes": genes_in_slot(slot, minus_cols_coord, minus_names)
                            }
                            slot_info.append(slot_dict)
                        # Display slots
                        if debug:
                            for idx, s in enumerate(slot_info):
                                print(f"Slot {idx+1}: {s['slot']}")
                                print(f"   + genes: {s['+ genes']}")
                                print(f"   - genes: {s['- genes']}")
                                print()
                        # Input: slot_info from previous step
                        # placeholder for empty slots
                        placeholder = ''
                        plus_length = {
                        name: end - start
                        for (start, end), name in zip(plus_cols_coord, plus_names)
                        }
                        minus_length = {
                            name: end - start
                            for (start, end), name in zip(minus_cols_coord, minus_names)
                        }
                        def compress_slots(slot_info):
                            def remove_empty_slots(slot_info):return [s for s in slot_info if s['+ genes'] or s['- genes']]
                            filtered_slots = remove_empty_slots(slot_info)
                            #return filtered_slots
                            def remove_redundant_single_strand_slots(slot_info):
                                """
                                Remove slots where a gene is alone on one strand and the opposite strand is empty,
                                but only if the same gene exists in another slot where the opposite strand is not empty.
                                """
                                # Step 1: find all genes that have non-empty opposite-strand occurrences
                                plus_with_overlap = set()
                                minus_with_overlap = set()
                                for s in slot_info:
                                    if s['+ genes'] and s['- genes']:
                                        plus_with_overlap.update(s['+ genes'])
                                    if s['- genes'] and s['+ genes']:
                                        minus_with_overlap.update(s['- genes'])
                                # Step 2: filter slots
                                filtered_slots = []
                                for s in slot_info:
                                    keep = True
                                    # If + genes exist but - genes empty, and gene is in plus_with_overlap → remove
                                    if s['+ genes'] and not s['- genes']:
                                        if any(g in plus_with_overlap for g in s['+ genes']):
                                            keep = False
                                    # If - genes exist but + genes empty, and gene is in minus_with_overlap → remove
                                    if s['- genes'] and not s['+ genes']:
                                        if any(g in minus_with_overlap for g in s['- genes']):
                                            keep = False
                                    if keep:
                                        filtered_slots.append(s)
                                return filtered_slots
                            # Example usage:
                            cleaned_slots = remove_redundant_single_strand_slots(filtered_slots)
                            def collapse_consecutive_genes(slot_info):
                                """
                                For consecutive slots where a gene repeats on a strand,
                                replace it with "" in all but the last occurrence.
                                """
                                # Process + strand
                                last_seen_plus = {}
                                for i, s in enumerate(slot_info):
                                    new_plus = []
                                    for g in s['+ genes']:
                                        if g in last_seen_plus:
                                            # Mark previous occurrences as "" except for last
                                            for idx in last_seen_plus[g]:
                                                slot_info[idx]['+ genes'] = [""] * len(slot_info[idx]['+ genes'])
                                            last_seen_plus[g] = [i]  # update last occurrence
                                        else:
                                            last_seen_plus[g] = [i]
                                        new_plus.append(g)
                                    s['+ genes'] = new_plus
                                # Process - strand
                                last_seen_minus = {}
                                for i, s in enumerate(slot_info):
                                    new_minus = []
                                    for g in s['- genes']:
                                        if g in last_seen_minus:
                                            # Mark previous occurrences as "" except for last
                                            for idx in last_seen_minus[g]:
                                                slot_info[idx]['- genes'] = [""] * len(slot_info[idx]['- genes'])
                                            last_seen_minus[g] = [i]  # update last occurrence
                                        else:
                                            last_seen_minus[g] = [i]
                                        new_minus.append(g)
                                    s['- genes'] = new_minus
                                return slot_info
                            collapsed_slots=collapse_consecutive_genes(cleaned_slots)
                            def fill_empty_genes(slot_info):
                                placeholder_html = ["\n\
                                                        <div class='cell'>\n\
                                                            <span class='gene' style='visibility:hidden'>\n\
                                                                |x00 LOC000000000\n\
                                                                <div class='coords'>000-000</div>\n\
                                                                <div class='length'>|x1</div>\n\
                                                            </span>\n\
                                                        </div>\n\
                                                    "]
                                for slot in slot_info:
                                    if not slot['+ genes']:
                                        slot['+ genes'] = placeholder_html
                                    if slot['+ genes']==[""]:
                                        slot['+ genes'] = placeholder_html
                                    if not slot['- genes']:
                                        slot['- genes'] = placeholder_html
                                    if slot['- genes']==[""]:
                                        slot['- genes'] = placeholder_html
                                return slot_info
                            collapsed_slots_with_placeholders=fill_empty_genes(collapsed_slots)
                            return collapsed_slots_with_placeholders
                        processed_slot_info=compress_slots(slot_info)
                        if type(limit_genes)==int:
                            def trim_islands_safe(slot_info, limit_genes=50):
                                """
                                Trim only the left and right edges of islands based on <span class='ca20'> in - genes.
                                Keeps everything between the leftmost and rightmost slots with <span class='ca20'>,
                                plus `gene_limit` slots before the first and after the last ca20 slot.
                                """
                                ca20_indices = []
                                # Find all slot indices containing <span class='ca20'> in - genes
                                for i, slot in enumerate(slot_info):
                                    for gene_html in slot['- genes']:
                                        if "<span class='ca20'>" in gene_html:
                                            ca20_indices.append(i)
                                            break  # first occurrence per slot is enough
                                if not ca20_indices:
                                    # Nothing to trim
                                    return slot_info
                                # Determine trimming boundaries
                                first_ca20 = min(ca20_indices)
                                last_ca20 = max(ca20_indices)
                                # Keep only `gene_limit` slots before the first and after the last ca20 slot
                                left_index = max(0, first_ca20 - limit_genes)
                                right_index = min(len(slot_info), last_ca20 + limit_genes + 1)
                                # Slice to keep only the window; everything between left_index and right_index is kept
                                trimmed_slots = slot_info[left_index:right_index]
                                return trimmed_slots
                            def trim_islands_safe(slot_info, limit_genes=50):
                                """
                                Trim islands based on <span class='ca20'> genes.
                                Keeps up to `gene_limit` slots before the leftmost and after the rightmost ca20 gene slots.
                                """
                                ca20_indices = []
                                # Find all slot indices containing <span class='ca20'> in + genes
                                for i, slot in enumerate(slot_info):
                                    for gene_html in slot['+ genes']:
                                        if "<span class='ca20'>" in gene_html:
                                            ca20_indices.append(i)
                                            break  # first occurrence per slot is enough
                                if not ca20_indices:
                                    # Nothing to trim
                                    return slot_info
                                # Determine leftmost and rightmost ca20 slot
                                first_ca20_idx = min(ca20_indices)
                                last_ca20_idx = max(ca20_indices)
                                # Compute window with gene_limit slots before and after
                                left_idx = max(0, first_ca20_idx - limit_genes)
                                right_idx = min(len(slot_info), last_ca20_idx + limit_genes + 1)  # +1 because slice is exclusive
                                # Slice the slots
                                trimmed_slots = slot_info[left_idx:right_idx]
                                return trimmed_slots
                            def trim_islands_safe(slot_info, limit_genes=50):
                                """
                                Trim islands based on <span class='ca20'> genes.
                                Keeps:
                                - All slots between first and last ca20
                                - Exactly `limit_genes` REAL (non-hidden) gene slots before first ca20
                                - Exactly `limit_genes` REAL (non-hidden) gene slots after last ca20
                                Removes everything outside that.
                                """
                                def is_real_gene(slot):
                                    """Check if slot contains a visible (non-hidden) gene"""
                                    for g in slot['+ genes'] + slot['- genes']:
                                        if "visibility:hidden" not in g:
                                            return True
                                    return False
                                def has_ca20(slot):
                                    """Check if slot contains ca20 gene"""
                                    for g in slot['+ genes'] + slot['- genes']:
                                        if "<span class='ca20'>" in g:
                                            return True
                                    return False
                                # --- find all ca20 indices ---
                                ca20_indices = [i for i, slot in enumerate(slot_info) if has_ca20(slot)]
                                if not ca20_indices:
                                    return slot_info
                                first_ca20 = min(ca20_indices)
                                last_ca20 = max(ca20_indices)
                                # --- expand LEFT counting real genes ---
                                left_idx = first_ca20
                                count = 0
                                i = first_ca20 - 1
                                while i >= 0 and count < limit_genes:
                                    if is_real_gene(slot_info[i]):
                                        count += 1
                                    left_idx = i
                                    i -= 1
                                # --- expand RIGHT counting real genes ---
                                right_idx = last_ca20
                                count = 0
                                i = last_ca20 + 1
                                while i < len(slot_info) and count < limit_genes:
                                    if is_real_gene(slot_info[i]):
                                        count += 1
                                    right_idx = i
                                    i += 1
                                # slice (+1 because right bound is inclusive)
                                return slot_info[left_idx:right_idx + 1]
                            processed_slot_info_trimmed=trim_islands_safe(processed_slot_info,limit_genes=limit_genes).copy()
                            if debug:
                                print("before trimming == after trimming")
                                print(processed_slot_info==processed_slot_info_trimmed)
                            if debug:
                                print("before trimming")
                                print(processed_slot_info)
                            if debug:
                                print("after trimming")
                                print(processed_slot_info_trimmed)
                            processed_slot_info_trimmed
                        def merge_plus_minus(slot_info):
                            updated_plus_col = []
                            updated_minus_col = []
                            for slot in slot_info:
                                # Flatten + genes list into merged list
                                for item in slot['+ genes']:
                                    updated_plus_col.append(item)
                                # Flatten - genes list into merged list
                                for item in slot['- genes']:
                                    updated_minus_col.append(item)
                            return updated_plus_col, updated_minus_col
                        if type(limit_genes)==int: 
                            updated_plus_cols, updated_minus_cols = merge_plus_minus(processed_slot_info_trimmed)
                        else:
                            updated_plus_cols, updated_minus_cols = merge_plus_minus(processed_slot_info)
                        return updated_plus_cols, updated_minus_cols,processed_slot_info
    def generate_html_from_slice(slice_df, output_file="report.html", pipes_target=200, max_text_width=25, save=1,old=0,limit_genes=50,debug=0,gene_pipe_distances=0):
        """
        Generate an HTML representation of a slice of a genome:
        - + strand on top, - strand below
        - pipes | indicate distance between genes
        - distances normalized based on a reference island
        - regions and island displayed for each gene
        - gene length shown as |x<multiplier> below start-end
        - islands visually aligned across strands
        """
        import ast
        import os
    
        html = []
    
        html.append("""
        <html>
        <head>
        <style>

        .mode-btn.active {
            background: #2d6cdf;
            color: white;
            font-weight: bold;
        }

        canvas {
    z-index: 10;
}

        .mode-btn {
            position: relative;
            z-index: 10001;
        }

        #modeIndicator {
            position: fixed;
            top: 10px;
            right: 10px;
            background: rgba(0,0,0,0.7);
            color: white;
            padding: 6px 10px;
            border-radius: 6px;
            font-family: monospace;
            z-index: 10001;
        }

        body { font-family: monospace; }
        .row { 
            white-space: nowrap; 
            line-height: 1.2; 
            display: flex;              /* ← ADD */
            align-items: flex-start;    /* ← ADD */
        }
        .column {
            display: flex;              /* ← ADD */
            flex-direction: column;     /* ← ADD */
        }
        .cell {
        text-align: right;
        }
        .seq { margin-bottom: 5px; }  
        .gene { display: inline-block; text-align: center; padding: 0 2px; vertical-align: top; }
        .ca20 { color: blue; font-weight: bold; }
        .coords { font-size: 8px; color: gray; }
        .length { font-size: 8px; color: brown; }
        .regions { font-size: 8px; max-width: 120px; overflow-x: auto; white-space: nowrap; }
        .islands { font-size: 8px; max-width: 120px; overflow-x: auto; white-space: nowrap; color: green; }
        .info { font-size: 8px; margin-bottom: 2px; }
        </style>
        </head>
        <body>
        """)
    
        # --- fix regions column ---
        def fix_regions(df):
            df = df.copy()
            df["regions"] = df["regions"].astype(object)
            for idx, val in df["regions"].items():
                if isinstance(val, str):
                    try:
                        df.at[idx, "regions"] = ast.literal_eval(val)
                    except:
                        df.at[idx, "regions"] = []
                elif val is None:
                    df.at[idx, "regions"] = []
            return df
    
        slice_df = fix_regions(slice_df)
    
        for seq, seq_group in slice_df.groupby("seq"):
            # --- reference island for pipe scale ---
            island_groups = list(seq_group.groupby("island"))
            ref_island, ref_group = max(
                island_groups,
                key=lambda x: x[1]["end"].max() - x[1]["start"].min()
            )
            ref_min = ref_group["start"].min()
            ref_max = ref_group["end"].max()
            ref_span = ref_max - ref_min
            PIPE_BP = max(1, ref_span / pipes_target)
    
            html.append(f"<div class='seq'><b>Seq: {int(seq)}</b></div>")
            html.append(f"<div class='info'>Reference island: {ref_island} | 1 pipe = {int(PIPE_BP)} bp</div>")
    
            # --- gap representation ---
            def gap_repr(prev_row, curr_row):
                dist = curr_row["start"] - prev_row["end"]
                pipes = max(1, int(dist / PIPE_BP))
                if curr_row["island"] != prev_row["island"]:
                    return f"| x{pipes}"
                else:
                    return "|" * pipes
    
            # --- build tracks ---
            def build_tracks(df):
                tracks = []
                for _, row in df.sort_values("start").iterrows():
                    placed = False
                    for track in tracks:
                        if all(row["start"] > g["end"] or row["end"] < g["start"] for g in track):
                            track.append(row)
                            placed = True
                            break
                    if not placed:
                        tracks.append([row])
                return tracks
    
            # --- split strands ---
            plus_df = seq_group[seq_group["strand"] == "+"]
            minus_df = seq_group[seq_group["strand"] == "-"]
    
            # --- compute min start for each island across strands for alignment ---
            island_ref_starts = {}
            for isl, isl_group in seq_group.groupby("island"):
                island_ref_starts[isl] = isl_group["start"].min()
    
            def overlaps(a_start, a_end, b_start, b_end):
                return not (a_end < b_start or a_start > b_end)
    
            # --- render tracks ---
            def render_tracks(tracks):
                out = []
                #2 or 1 or more
    
                gap_length_positions={1:0}
                from itertools import zip_longest
    
                if not len(tracks):
                    return [[[0,9999999999999999999999999999]],{1: 0},
    [
    "\n\
                                                        <div class='cell' style='visibility:hidden'>\n\
                                                            <span class='gene'>\n\
                                                                |x00 LOC000000000\n\
                                                                <div class='coords'>0-9999999999999999999999999999</div>\n\
                                                                <div class='length'>|x0</div>\n\
                                                            </span>\n\
                                                        </div>\n\
                                                    "
    ]]
                # --- Initialize the first track as top row ---
                top_track = tracks[0]
                top_positions = []  # store start/end positions in chars
                # First, render the top track normally and record positions
                line = ""
                prev_row = None
                columns = []
                added_gene_ids=[]
                for row in tracks[0]:
                    columns.append({
                        "start": row["start"],
                        "end": row["end"],
                        "genes": [row],  # first row gene
                        "width": None    # will compute later
                    })
                for track in tracks[1:]:
                    for row in track:
                        # find overlapping column
                        for col in columns:
                            if not (row["end"] < col["start"] or row["start"] > col["end"]):
                                
                                if not (row["gene_id"] in added_gene_ids):
                                    col["genes"].append(row)
                                    added_gene_ids.append(row["gene_id"])
                                break
                out = []
                max_islands = len(set((col["genes"])[0]['island'] for col in columns))
                max_rows    = max(len(col["genes"]) for col in columns)
    
                column_htmls = [""] * len(columns)
                for r in range(max_rows):
                    #start of row loop in rows
                    line = ""
                    prev_gene_end = None
                    prev_island = None
                    col_cells = [""] * len(columns)
                    for col_index,col in enumerate(columns):
                        #start of column loop in columns of a row loop
                        # all cells in this column
                        if r < len(col["genes"]):
                            row = col["genes"][r]
                            addition=""
                            # --- horizontal pipes based on distance from previous gene ---
                            if (prev_gene_end is not None) and r==0:
                                distance = max(1, int((row["start"] - prev_gene_end) / PIPE_BP))
                                if prev_island==row["island"]:
                                    #line += "|" * distance
                                    if gene_pipe_distances:
                                        addition= "|" * distance
                                    else:
                                        addition=f"|x{distance}"
                                else:
                                    #line += f"|x{distance}"
                                    addition=f"|x{distance}"
                                    gap_length_positions[int(row["island"])]=col_index
                            prev_gene_end = row["end"]
                            prev_island = row["island"]
                            # gene block
                            label = str(row["gene_symbol"])
                            if row.get("flag") == "ca20":
                                label = f"<span class='ca20'>{label}</span>"
                            gene_len = int(row["end"] - row["start"])
                            pipe_len = max(1, int(gene_len / PIPE_BP))
                            length_info = f"|x{pipe_len} ({gene_len} bp)"
                            regions = row.get("regions", [])
                            if regions:
                                regions = ", ".join([str(r) for r in regions])
                                if len(regions) > max_text_width:
                                    regions = regions[:max_text_width-3] + "..."
                            else:
                                regions = ""
                            gene_block = f"""
                            <div class='cell'>
                                {addition}
                                <span class='gene'>
                                    {label}
                                    <div class='coords'>{int(row['start'])}-{int(row['end'])}</div>
                                    <div class='length'>{length_info}</div>
                                    <div class='regions'>{regions}</div>
                                </span>
                            </div>
                            """
                            #go here again back
                            col_index# index of current column
                            col_cells[col_index] = gene_block
                        else:
                            #col_cells[col_index] = "<div class='cell'>&nbsp;</div>"
                            col_cells[col_index] = "<div class='cell'></div>"
                            #empty_block = gene_block.replace("<span class='gene'>","<span class='gene' style='visibility:hidden'>")
                            #col_cells[col_index] = """
                            #<div class='cell'>
                            #    <span class='gene' style='visibility:hidden'>
                            #        XXXXX
                            #        <div class='coords'>000-000</div>
                            #        <div class='length'>|x1</div>
                            #    </span>
                            #</div>
                            #"""#empty block
                        #end of one column loop in columns of a row loop
                    #end of column loop in columns of a row loop
                    for i in range(len(columns)):
                        column_htmls[i] += col_cells[i]
                    #end of one row loop in rows
                #end of row loop in rows
                '''
                # ✅ ADD THIS (OUTSIDE r loop)
                line = "".join(
                    f"<div class='column'>{col_html}</div>"
                    for col_html in column_htmls
                )
                out.append(f"<div class='row'>{line}</div>")
                return gap_length_positions,out
                '''
                columns_coordinates=[[column['start'],column['end']] for column in columns]
                return columns_coordinates,gap_length_positions,column_htmls
            plus_tracks = build_tracks(plus_df)
            minus_tracks = build_tracks(minus_df)
            plus_columns_coordinates,plus_gap_length_positions,plus_tracks_html=render_tracks(plus_tracks)
            out=[]
            line = "".join(
                    f"<div class='column'>{col_html}</div>"
                    for col_html in plus_tracks_html
                )
            out.append(f"<div class='row'>{line}</div>")
            minus_columns_coordinates,minus_gap_length_positions,minus_tracks_html=render_tracks(minus_tracks)
            out=[]
            line = "".join(
                    f"<div class='column'>{col_html}</div>"
                    for col_html in minus_tracks_html
                )
            out.append(f"<div class='row'>{line}</div>")
            # Get all islands from both plus and minus gap positions
            all_islands = sorted(set(list(plus_gap_length_positions.keys()) + list(minus_gap_length_positions.keys())))
            from itertools import zip_longest
            print("plus_columns_coordinates")
            print(plus_columns_coordinates)
            print("minus_columns_coordinates")
            print(minus_columns_coordinates)
            def build_island_blocks_html(plus_tracks_html, minus_tracks_html, plus_gap_length_positions, minus_gap_length_positions):
                """
                Build HTML with horizontal blocks per island:
                - inside each island block:
                    + strand label
                    plus strand columns left→right (horizontally)
                    - strand label
                    minus strand columns left→right (horizontally)
                - next island block to the right
                """
                all_islands = sorted(set(list(plus_gap_length_positions.keys()) + list(minus_gap_length_positions.keys())))
                island_blocks_html = []
                for isl in all_islands:
                    # --- slice plus columns for this island ---
                    plus_start = plus_gap_length_positions.get(isl, 0)
                    plus_end = min([v for k,v in plus_gap_length_positions.items() if k>isl] + [len(plus_tracks_html)])
                    plus_cols = plus_tracks_html[plus_start:plus_end]
                    plus_cols_coord=plus_columns_coordinates[plus_start:plus_end]
                    # --- slice minus columns for this island ---
                    minus_start = minus_gap_length_positions.get(isl, 0)
                    minus_end = min([v for k,v in minus_gap_length_positions.items() if k>isl] + [len(minus_tracks_html)])
                    minus_cols = minus_tracks_html[minus_start:minus_end]
                    minus_cols_coord=minus_columns_coordinates[minus_start:minus_end]
                    # --- build plus strand row (columns left→right) ---
                    #plus_row_html = "<div class='row'><div>+ strand</div>" + "".join(f"<div class='column'>{col}</div>" for col in plus_cols) + "</div>"
                    """
                    plus_row_html = "<div class='row'><div style='font-size:24px; font-weight:bold;'>&#43;</div>" + \
                                    "".join(f"<div class='column'>{col}</div>" for col in plus_cols) + "</div>"
                    """
                    # --- build minus strand row (columns left→right) ---
                    #minus_row_html = "<div class='row'><div>- strand</div>" + "".join(f"<div class='column'>{col}</div>" for col in minus_cols) + "</div>"
                    """
                    minus_row_html = "<div class='row'><div style='font-size:24px; font-weight:bold;'>&#8722;</div>" + \
                                     "".join(f"<div class='column'>{col}</div>" for col in minus_cols) + "</div>"
                    """
                    print("len(plus_cols)")
                    print(len(plus_cols)) 
                    print("plus_cols_coord")
                    print(plus_cols_coord)
                    print("plus_cols")
                    print(plus_cols)
                    print("len(minus_cols)")
                    print(len(minus_cols))
                    print("minus_cols_coord")
                    print(minus_cols_coord)
                    print("minus_cols")
                    print(minus_cols)
                    iter_plus_cols =iter(plus_cols )
                    iter_minus_cols=iter(minus_cols)
                    #beginning of plus row
                    plus_row_html = "<div class='row'><div style='font-size:24px; font-weight:bold;'>&#43;</div>" #+ \
                                    #"".join(f"<div class='column'>{col}</div>" for col in plus_cols) 
                                    #+ "</div>"
                    #old
                    if old:
                        plus_row_html += "".join(f"<div class='column'>{col}</div>" for col in plus_cols)
                    #beginning of minus row
                    minus_row_html = "<div class='row'><div style='font-size:24px; font-weight:bold;'>&#8722;</div>" #+ \
                                     #"".join(f"<div class='column'>{col}</div>" for col in minus_cols) 
                                     #+ "</div>"
                    #old
                    if old:
                        minus_row_html += "".join(f"<div class='column'>{col}</div>" for col in minus_cols) 
                    if not old:
                        updated_plus_cols, updated_minus_cols,processed_slot_info=\
                        update_plus_minus_col(plus_cols_coord,plus_cols,minus_cols_coord,minus_cols,debug=debug,limit_genes=limit_genes)
                        plus_row_html += "".join(f"<div class='column'>{col}</div>" for col in updated_plus_cols)
                        minus_row_html += "".join(f"<div class='column'>{col}</div>" for col in updated_minus_cols)
                    plus_row_html += "</div>"
                    minus_row_html += "</div>"
                    # --- wrap island block ---
                    island_html = "<div class='column'>" + plus_row_html + minus_row_html + "</div>"
                    island_blocks_html.append(island_html)
                # --- horizontally stack all island blocks ---
                full_html = "<div class='row'>" + "".join(island_blocks_html) + "</div>"
                return full_html
            # usage:
            row_html = build_island_blocks_html(
                plus_tracks_html, 
                minus_tracks_html, 
                plus_gap_length_positions, 
                minus_gap_length_positions
            )
            html.append(row_html)
        html.append("</body></html>")
        if not save:
            return "".join(html)
        # ---- save safely ----
        tmp_file = output_file + ".tmp"
        with open(tmp_file, "w") as f:
            f.write("".join(html))
        os.replace(tmp_file, output_file)
        print(f"Saved to {output_file}")
        #the end of the newest newest
#working version of 29.4
    def draw_lineage_only(lineage_tree, html_file="tree.html",save=1,redraw_all_species_reports=0):
        from pyvis.network import Network
        from IPython.display import display, IFrame
        # 1️⃣ Compute lineage positions
        def compute_lineage_positions(tree, x_spacing=300, y_spacing=120):
            roots = [n for n, d in tree.in_degree() if d == 0]
            if not roots:
                raise ValueError("Tree has no root")
            root = roots[0]
    
            depth = {}
    
            def dfs_depth(node, d=0):
                depth[node] = d
                for child in sorted(tree.successors(node)):
                    dfs_depth(child, d + 1)
    
            dfs_depth(root)
    
            pos_y = {}
            leaf_index = 0
    
            def assign_y(node):
                nonlocal leaf_index
                children = sorted(tree.successors(node))
    
                if not children:
                    y = leaf_index * y_spacing
                    pos_y[node] = y
                    leaf_index += 1
                    return y
    
                child_ys = [assign_y(c) for c in children]
                y = (child_ys[0] + child_ys[-1]) / 2
                pos_y[node] = y
                return y
    
            assign_y(root)
    
            positions = {}
            for node in tree.nodes():
                positions[node] = (depth[node] * x_spacing, pos_y[node])
    
            return positions
        ############################################################################start indent because of autoload
        # ----------------------------
        # 2️⃣ Build PyVis network
        # ----------------------------
        net = Network(
            height="900px",
            width="100%",
            directed=True,
            notebook=False,
            cdn_resources="in_line"
        )
        before_o9=True
        if before_o9 and not from_scratch:

            print("lineage nodes:", lineage_tree.number_of_nodes())
            print("lineage edges:", lineage_tree.number_of_edges())
            import networkx as nx
            
            cycles = list(nx.simple_cycles(lineage_tree))
            print("cycles found:", len(cycles))
            
            if cycles:
                print("first cycle:", cycles[0])

            print("=== LINEAGE NODES ===")
            for node, attrs in lineage_tree.nodes(data=True):
                print(node, attrs)
            
            print("\n=== LINEAGE EDGES ===")
            for parent, child, attrs in lineage_tree.edges(data=True):
                print(parent, "->", child, attrs)
            
                
            positions = compute_lineage_positions(lineage_tree)
            # 3️⃣ Add nodes
            for node in lineage_tree.nodes():
                x, y = positions[node]
                if not(lineage_tree.out_degree(node) == 0):
                    net.add_node(
                        node,
                        label=str(node),
                        title=str(node),
                        shape="box",
                        x=x,
                        y=y,
                        fixed={"x": False, "y": False}
                    )
                if (lineage_tree.out_degree(node) == 0):
                    bg_id=str(node)
                    species_val = str(node)
                    if species_val=="Amia calva":species_val="Amia ocellicauda"
                    if "2015" in species_val:species_val="Salvelinus sp. IW2-2015"
                    html_report = generate_html_from_slice(report_df[report_df["species"] == species_val], save=0)#old
                    #html_report = generate_aligned_html(report_df[report_df["species"] == species_val], save=0)#
                    import imgkit
                    import os
                    
                    os.makedirs(o5_dir_path+folder_for_png_reports, exist_ok=True)
                    img_file = o5_dir_path+folder_for_png_reports+f"/{species_val} island report.png"
                    example_file = o5_dir_path+folder_for_png_reports+f"/{species_val} example report.html"
                    html_report=None
                    import os.path
                    if (redraw_all_species_reports==True and os.path.isfile(example_file)) or (not os.path.isfile(example_file)):
                        print("\033[94mmaking html about "+str(species_val)+"\033[0m")
                        html_report=generate_html_from_slice(report_df[report_df["species"] == species_val],output_file=example_file, save=1)
                        #generate_aligned_html(report_df[report_df["species"] == species_val],output_file=example_file, save=1)
                    if html_report is None:
                        with open(example_file, "r", encoding="utf-8") as f:
                            html_report = f.read()
                        #html_report="<div></div>"
                    # Add large species name above the report
                    species_title_html = f"<div style='font-size:28px; font-weight:bold; text-align:center; margin-bottom:20px'>{species_val}</div>"
                    # Combine title and report
                    html_report_with_title = species_title_html + html_report
                    if (redraw_all_species_reports==True and os.path.isfile(img_file)) or (not os.path.isfile(img_file)):
                        print("\033[94mmaking png about "+str(species_val)+"\033[0m")
                        imgkit.from_string([html_report_with_title,html_report][1], img_file, options={"format":"png","quiet":""})
                    # Create a new “side node” to hold the report
                    #side_id = f"{bg_id}_report"
                    side_id = bg_id
                    # Offset so it doesn’t overlap the leaf
                    from PIL import Image
                    if os.path.exists(img_file):
                        net.add_node(
                            node,
                            title=str(species_val),
                            label=str(species_val),
                            shape="image",
                            image=img_file[len(o5_dir_path)+1:],
                            x=x,
                            y=y,
                            fixed={"x": False, "y": False}
                        )
            # 4️⃣ Add edges (STRAIGHT)
            for u, v in lineage_tree.edges():
                net.add_edge(u, v)
            print("I am printing now the value of o9")
        #end of before_o9 clause
        if not o9:
            print("NOT o9 NOT o9 NOT o9 NOT o9 NOT o9 NOT o9 NOT o9 NOT o9 NOT o9 NOT o9 NOT o9 NOT o9 NOT o9 NOT o9 NOT o9 NOT o9 NOT o9 NOT o9 NOT o9 NOT o9 NOT o9 NOT o9 NOT o9 NOT o9 NOT o9 NOT o9 ")
        if o9:
            # start of ALIGNMENT(as opposed to lineage) GRAPH
            import networkx as nx
            # GENE TREE GRAPH
            if before_o9 and not from_scratch:
    
                print("=== NODES ===")
                for node in gene_tree.nodes():
                    print("\nNODE:", node)
                    # parents
                    parents = list(gene_tree.predecessors(node))
                    print("parents:", parents)
                    # children
                    children = list(gene_tree.successors(node))
                    print("children:", children)
                    # node properties
                    props = gene_tree.nodes[node]
                    print("properties:")
                    for key, val in props.items():
                        print("   ", key, "=", val)
                import networkx as nx
                # position gene tree separately from lineage tree
                #start of code about layout
                from collections import defaultdict
                gene_x_offset = -15000
                gene_y_offset = 0
                # FIND ROOTS
                roots = [
                    n for n in gene_tree.nodes()
                    if gene_tree.in_degree(n) == 0
                ]
                # SUBTREE SIZE
                subtree_size = {}
                def count_subtree(node):
                    children = list(gene_tree.successors(node))
                    if not children:
                        subtree_size[node] = 1
                        return 1
                    total = 0
                    for child in children:
                        total += count_subtree(child)
                    subtree_size[node] = total
                    return total
                for r in roots:
                    count_subtree(r)
                # HIERARCHICAL TREE LAYOUT
                gene_positions = {}
                x_spacing = 350
                y_spacing = 120
                current_y = [0]
                def place_node(node, depth=0):                
                    children = list(gene_tree.successors(node))
                    x = depth * x_spacing + gene_x_offset
                    # LEAF NODE
                    if not children:
                        y = current_y[0]
                        current_y[0] += y_spacing
                        gene_positions[node] = (
                            x,
                            y + gene_y_offset
                        )
                        return y
                    # -------------------------
                    # INTERNAL NODE
                    # -------------------------
                    child_ys = []
                    for child in children:
                        cy = place_node(child, depth + 1)
                        child_ys.append(cy)
                    # center parent vertically
                    y = sum(child_ys) / len(child_ys)
                    gene_positions[node] = (
                        x,
                        y + gene_y_offset
                    )
                    return y
                # place all roots
                for r in roots:
                    place_node(r)
                #end of code about layout
                # add gene tree nodes
                pending_pass_nodes = []
                pending_pass_edges = []
                edges_to_skip = set()
                for node in gene_tree.nodes():
                #start of for node in gene_tree.nodes():
                    x, y = gene_positions[node]
                    props = gene_tree.nodes[node]
                    # CASE 1: node has "label" property
                    if "label" in props:
                        full_label = props["label"]
                        parts = full_label.split("__")
                        # take everything after last "__"
                        # parent labels
                        parents = list(gene_tree.predecessors(node))
                        same_parent_prefix = False
                        node_label_prefix=""
                        if parents:
                            parent = parents[0]
                            node_label_prefix=""
                            if "taxon" in gene_tree.nodes[parent] or "start_of_single_species" in gene_tree.nodes[parent]:
                                if "taxon" in gene_tree.nodes[parent]:
                                    parent_label = gene_tree.nodes[parent]["taxon"]
                                if "start_of_single_species" in gene_tree.nodes[parent]:
                                    parent_label = gene_tree.nodes[parent]["start_of_single_species"]

                                def species_prefix(label):
                                    label = str(label)
                                    if "IW2" in label:
                                        return "Salvelinus spIW22015"
                                    return label.split("__")[0].replace("_", " ")

                                    
                                same_parent_prefix = (
                                    species_prefix(parent_label)
                                    == species_prefix(full_label)
                                )
                                node_label_prefix=species_prefix(full_label)
                        else:
                            parsed_label = full_label
                        print()
                        print(gene_tree.nodes[node])
                        print("dict(gene_tree.nodes[parent])==dict()",dict(gene_tree.nodes[parent])==dict())
                        print("same_parent_prefix",same_parent_prefix)
                        #start of inserting pass-through node about species
                        if not same_parent_prefix and not dict(gene_tree.nodes[parent])==dict():
                            pass
                            # =====================================
                            # INSERT PASS-THROUGH NODE
                            # =====================================
                            parent_x, parent_y = gene_positions[parent]
                            child_x, child_y = gene_positions[node]
                            mid_x = (parent_x + child_x) / 2
                            mid_y = (parent_y + child_y) / 2
                            pass_node_id = f"pass_{parent}_{node}"
                            # save node for later creation
                            pending_pass_nodes.append({
                                "id": pass_node_id,
                                "x": mid_x,
                                "y": mid_y,
                                "label": str(node_label_prefix),
                                "title": str(node_label_prefix)
                            })
                            # save edges for later creation
                            pending_pass_edges.append((
                                f"gene_{parent}",
                                pass_node_id
                            ))
                            pending_pass_edges.append((
                                pass_node_id,
                                f"gene_{node}"
                            ))
                            # mark original edge for skipping
                            edges_to_skip.add((
                                f"gene_{parent}",
                                f"gene_{node}"
                            ))
                        #end of inserting pass-through node aout species
                        if len(parts) >= 3 and (dict(gene_tree.nodes[parent])==dict() or same_parent_prefix):
                            its = iter([part for part in parts[::-1] if part != ""])
                            parsed_label = "".join(
                                [next(its), "____", next(its)][::-1]
                            )
                        else:#never in part >= 3
                            parsed_label = full_label
                        node_label = parsed_label
                        node_title = full_label
                    # CASE 2: use lineage
                    elif "lineage" in props:
                        lineage = props["lineage"]
                        node_label = lineage[-1]
                        node_title = " > ".join(lineage)
                        node_title = str(lineage)
                    # fallback
                    else:
                        node_label = str(node)
                        node_title = str(node)
                    net.add_node(
                        f"gene_{node}",
                        label=node_label,
                        title=node_title,
                        shape="dot",
                        color="black",
                        x=x,
                        y=y,
                        fixed={"x": False, "y": False}
                    )
                #end of for node in gene_tree.nodes():
                # ADD PASS-THROUGH NODES
                for n in pending_pass_nodes:
                    net.add_node(
                        n["id"],
                        label=n["label"],
                        title=n["title"],
                        shape="dot",
                        size=8,
                        color="gray",
                        x=n["x"],
                        y=n["y"],
                        fixed={"x": False, "y": False}
                    )
                # ADD PASS-THROUGH EDGES
                for u, v in pending_pass_edges:
                    net.add_edge(
                        u,
                        v,
                        color="black"
                    )
                # add gene tree edges
                for u, v in gene_tree.edges():
                    # skip edges replaced by pass-through nodes
                    if (
                        "edges_to_skip" in locals()
                        and (f"gene_{u}", f"gene_{v}") in edges_to_skip
                    ):
                        continue
                    net.add_edge(
                        f"gene_{u}",
                        f"gene_{v}",
                        color="black"
                    )
                #start of adding intermediate nonnumber and nonleaf "label"(original "taxon" and "start_of_single_species") nodes
                #DO CODE HERE
                # =====================================
                # TRAVERSE EXISTING PYVIS NET
                # =====================================
                """
                print("\n" + "=" * 60)
                print("TRAVERSING net NODES")
                print("=" * 60)
                # -------------------------
                # print all nodes
                # -------------------------
                for node in net.nodes:
                    print("\n------------------------")
                    # full node dict
                    print("RAW NODE:")
                    print(node)
                    # id
                    node_id = node.get("id")
                    print("ID:", node_id)
                    # label
                    label = node.get("label")
                    print("LABEL:", label)
                    # title
                    title = node.get("title")
                    print("TITLE:", title)
                    # shape
                    print("SHAPE:", node.get("shape"))
                    # coordinates
                    print("X:", node.get("x"))
                    print("Y:", node.get("y"))
                print("\n")
                print("=" * 60)
                print("TRAVERSING net EDGES")
                print("=" * 60)
                # -------------------------
                # print all edges
                # -------------------------
                for edge in net.edges:
                    print("\n------------------------")
                    print("RAW EDGE:")
                    print(edge)
                    source = edge.get("from")
                    target = edge.get("to")
                    print("FROM:", source)
                    print("TO:", target)
                print("\nDONE")
                """
                # =====================================
                # BUILD COLLECTION OF INTERMEDIATE TAXA
                # =====================================
                # =====================================
                # BUILD MEMORY OF POSSIBLE INTERMEDIATE
                # CHAINS FOR CONSECUTIVE TAXON PAIRS
                # =====================================
                # =====================================
                # BUILD MEMORY OF POSSIBLE INTERMEDIATE
                # CHAINS FOR CONSECUTIVE TAXON PAIRS
                # =====================================
                from collections import defaultdict
                # -------------------------------------------------
                # node lookup
                # -------------------------------------------------
                node_by_id = {
                    n["id"]: n
                    for n in net.nodes
                }
                # adjacency
                children_of = defaultdict(list)
                for e in net.edges:
                    children_of[e["from"]].append(e["to"])
                # helpers
                def get_label(node_id):
                    return str(
                        node_by_id[node_id].get("label", "")
                    ).strip()
                def is_digits_only(label):
                    if label is None:
                        return True
                    return str(label).strip().isdigit()
                def is_leaf(node_id):
                    return len(children_of[node_id]) == 0
                def is_taxon(node_id):
                    # skip leaves
                    if is_leaf(node_id):
                        return False
                    label = get_label(node_id)
                    # skip numeric labels
                    if is_digits_only(label):
                        return False
                    return True
                # STEP 1:
                # FIND ALL CONSECUTIVE TAXON PAIRS
                consecutive_pairs = set()
                for start_id in node_by_id:
                    if not is_taxon(start_id):
                        continue
                    start_label = get_label(start_id)
                    stack = [start_id]
                    visited = set()
                    while stack:
                        current = stack.pop()
                        if current in visited:
                            continue
                        visited.add(current)
                        for child in children_of[current]:
                            # --------------------------------
                            # found next taxon
                            # --------------------------------
                            if is_taxon(child):
                                end_label = get_label(child)
                                # SKIP SAME LABEL
                                if start_label == end_label:
                                    continue
                                consecutive_pairs.add(
                                    (start_label, end_label)
                                )
                                # IMPORTANT:
                                # stop traversal here
                                continue
                            # continue through non-taxa
                            stack.append(child)
                # =====================================
                # STEP 2:
                # SEARCH FOR INTERMEDIATE CHAINS
                # =====================================
                pair_memory = {}
                # recursive search
                def find_paths(current_id,
                               target_label,
                               start_label,
                               current_chain,
                               results,
                               visited):
                    if current_id in visited:
                        return
                    visited.add(current_id)
                    for child in children_of[current_id]:
                        # taxon node
                        if is_taxon(child):
                            child_label = get_label(child)
                            # reached target
                            if child_label == target_label:
                                cleaned_chain = [
                                    x for x in current_chain
                                    if x != start_label
                                    and x != target_label
                                ]
                                # remove duplicates preserving order
                                deduped_chain = []
                                for x in cleaned_chain:
                                    if x not in deduped_chain:
                                        deduped_chain.append(x)
                                cleaned_chain = deduped_chain
                                if cleaned_chain not in results:
                                    results.append(cleaned_chain)
                            else:
                                # ----------------------------
                                # add intermediate taxon
                                # BUT NOT if equal to endpoints
                                # ----------------------------
                                new_chain = list(current_chain)
                                if (
                                    child_label != start_label
                                    and child_label != target_label
                                ):
                                    new_chain.append(child_label)
                                find_paths(
                                    child,
                                    target_label,
                                    start_label,
                                    new_chain,
                                    results,
                                    visited.copy()
                                )
                        # non-taxon node
                        else:
                
                            find_paths(
                                child,
                                target_label,
                                start_label,
                                current_chain,
                                results,
                                visited.copy()
                            )
                # PROCESS PAIRS
                for start_label, end_label in consecutive_pairs:
                    all_intermediate_chains = []
                    # all nodes with start_label
                    start_nodes = []
                    for nid in node_by_id:
                        if is_taxon(nid):
                            if get_label(nid) == start_label:
                                start_nodes.append(nid)
                    # search
                    for s in start_nodes:
                        results = []
                        find_paths(
                            s,
                            end_label,
                            start_label,
                            [],
                            results,
                            set()
                        )
                        for r in results:
                            # exclude direct path
                            if len(r) > 0:
                                if r not in all_intermediate_chains:
                                    all_intermediate_chains.append(r)
                    pair_memory[
                        (start_label, end_label)
                    ] = all_intermediate_chains
                # PRINT MEMORY
                print("\n" + "=" * 80)
                print("PAIR MEMORY")
                print("=" * 80)
                pair_memory_copy={key:val for key,val in pair_memory.items()}
                merged_memory={key:[] for key,val in pair_memory.items()}
                for pair, chains in sorted(pair_memory_copy.items()):
                    print("\n-----------------------------------")
                    print(pair)
                    print("INTERMEDIATES:")
                    print("[")
                    if len(chains) == 0:
                        print("    ")#nothing
                    for c in chains:
                        print("   ", c)#someting
                    print("]")
                    # PRINT MERGED MEMORY
                    print("\n" + "=" * 80)
                    print("MERGED INTERMEDIATES")
                    print("=" * 80)
                    # MERGE USING CANONICAL LINEAGE ORDER
                    def merge_by_lineage(chains, dataframe):
                        # collect unique taxa
                        taxa = []
                        for chain in chains:
                            for x in chain:
                                if x not in taxa:
                                    taxa.append(x)
                        # nothing to merge
                        if len(taxa) <= 1:
                            return taxa
                        # search lineage containing all taxa
                        for lineage in dataframe["lineage"]:
                            import ast
                            if isinstance(lineage, str):
                                try:
                                    lineage = ast.literal_eval(lineage)
                                except:
                                    continue
                            if not isinstance(lineage, list):
                                continue
                            lineage_set = set(lineage)
                            # lineage must contain all taxa
                            if all(x in lineage_set for x in taxa):
                                # preserve canonical lineage order
                                merged = [
                                    x for x in lineage
                                    if x in taxa
                                ]
                                return merged
                        # fallback
                        return taxa
                    merged = merge_by_lineage(
                        chains,
                        DATAFRAME_WITH_LINEAGES
                    )
                    print(merged)
                    merged_memory[pair]=merged
                    print("\n-----------------------------------")
                # APPLY REWRITING
                print("merged_memory")
                print(merged_memory)
                # EDGE-BASED REWRITE (CORRECT VERSION)
                from collections import defaultdict
                # map node id -> label
                node_label = {
                    n["id"]: n.get("label", "")
                    for n in net.nodes
                }
                # snapshot edges (VERY IMPORTANT)
                edges_snapshot = list(net.edges)
                def lerp(a, b, t):
                    return a + (b - a) * t
                for e in edges_snapshot:
                    u_id = e["from"]
                    v_id = e["to"]
                    u_label = node_label.get(u_id, "")
                    v_label = node_label.get(v_id, "")
                    # skip invalid labels
                    if str(u_label).isdigit() or str(v_label).isdigit():
                        continue
                    # check merged memory
                    chain = merged_memory.get((u_label, v_label), [])
                    if not chain:
                        continue
                    print("rewriting edge:", u_label, "->", v_label)
                    # remove original edge
                    net.edges = [
                        x for x in net.edges
                        if not (x["from"] == u_id and x["to"] == v_id)
                    ]
                    # get coordinates
                    def safe_pos(node_id):
                        if node_id in positions:
                            return positions[node_id]
                        # fallback: try reading from net.nodes
                        for n in net.nodes:
                            if n["id"] == node_id:
                                return (n.get("x", 0), n.get("y", 0))
                        # absolute last fallback
                        return (0, 0)
                    x1, y1 = safe_pos(u_id)
                    x2, y2 = safe_pos(v_id)
                    prev_id = u_id
                    n = len(chain)
                    for i, label in enumerate(chain, start=1):
                        t = i / (n + 1)
                        mid_x = lerp(x1, x2, t)
                        mid_y = lerp(y1, y2, t)
                        mid_id = f"auto_{u_id}_{v_id}_{i}"
                        net.add_node(
                            mid_id,
                            label=label,
                            title=label,
                            shape="dot",
                            color="orange",
                            x=mid_x,
                            y=mid_y,
                            fixed={"x": False, "y": False}
                        )
                        net.add_edge(prev_id, mid_id)
                        prev_id = mid_id
                    net.add_edge(prev_id, v_id)
                #end of adding intermediate nonnumber and nonleaf "label"(original "taxon" and "start_of_single_species") nodes
                # end of ALIGNMENT(as opposed to lineage) GRAPH
            #end of second clause of if before_o9   
            print("\n" + "=" * 100)
            '''print("NODE DUMP")
            print("=" * 100)
            node_map = {n["id"]: n for n in net.nodes}
            children = {}
            for e in net.edges:
                children.setdefault(e["from"], []).append(e["to"])
            for node_id, node in node_map.items():
                label = node.get("label", "")
                title = node.get("title", "")
                print()
                print("NODE ID :", repr(node_id))
                print("LABEL   :", repr(label))
                print("TITLE   :", repr(title))
                child_ids = children.get(node_id, [])
                print("CHILD COUNT:", len(child_ids))
                for child_id in child_ids:
                    child = node_map.get(child_id)
                    if child is None:
                        print("   CHILD:", repr(child_id), "MISSING")
                        continue
            
                    print(
                        "   CHILD:",
                        repr(child_id),
                        "LABEL=",
                        repr(child.get("label", ""))
                    )
            print("\nEND NODE DUMP")'''
            print("=" * 100)


        
        
        # ----------------------------
        # 5️⃣ Options (important)
        # ----------------------------
        net.set_options("""
        {
          "physics": {
            "enabled": false
          },
          "interaction": {
            "dragNodes": true,
            "dragView": true,
            "zoomView": true,
            "navigationButtons": true,
            "multiselect": true,
            "selectConnectedEdges": false,
            "selectable": true
          },
          "layout": {
            "hierarchical": false
          },
          "edges": {
            "smooth": false,
            "arrows": { "to": { "enabled": true } }
          }
        }
        """)
    
        # ----------------------------
        # 6️⃣ Save + inject controls + display
        # ----------------------------
        net.save_graph(html_file)
        # --- Read generated HTML ---
        with open(html_file, "r", encoding="utf-8") as f:
            html = f.read()
        # --- Inject controls ---
        #again custom_controls
        #import os
        #print("os.getcwd()os.getcwd()os.getcwd()os.getcwd()os.getcwd()os.getcwd()os.getcwd()os.getcwd()os.getcwd()os.getcwd()os.getcwd()os.getcwd()")
        #print(os.getcwd())
        merge_code = open("./scripts/merge_utils.js").read()

        if original_newick_for_distances is None:
            newick_text_now = None
        else:
            with open(original_newick_for_distances) as f:
                newick_text_now = f.read()
        
        import json

        importhtml2=f"""<script type="text/javascript">const original_newick_for_distances = {json.dumps(newick_text_now)};</script>"""

        importhtml = f"""<script type="text/javascript">{merge_code}</script>"""*0
        custom_controls = importhtml+importhtml2+"""
        <script type="text/javascript">
        // ======================
        // TOOL STATE
        // ======================
        let copiedObject = null;
        let oneSimplificationTypeAtATime = false;
        let simplificationMode = 0;
        let careful = false;
        let lessAggressive = false;
        let forbidRelayout = false;
        let mode = "pan";
        let drawing = false;
        let objects = [];
        let currentObject = null;
        let selectedObject = null;
        let offsetX = 0, offsetY = 0;
        let lasso = [];
        let isLassoing = false;
        let stretchXFactor = 1;
        let stretchYFactor = 1;
        let brushSize = 2;
        let brushColor = "blue";   // default
        let resizingNode = null;
let resizeSide = null;
let resizeStartPos = null;
let redrawScheduled = false;
        window.__speciesMarkerNodes = [];
window.__speciesMarkerEdges = [];
window.__processed_branchings ??= new Set();
window.__pass1_selected_branchings ??= [];
window.__lastGeneTreeSignature = null;
window.__copiedSubtree = null;




        function pointInPolygon(point, polygon) {
    let x = point.x, y = point.y;
    let inside = false;
    for (let i = 0, j = polygon.length - 1; i < polygon.length; j = i++) {
        const xi = polygon[i].x, yi = polygon[i].y;
        const xj = polygon[j].x, yj = polygon[j].y;
        const intersect =
            ((yi > y) !== (yj > y)) &&
            (x < (xj - xi) * (y - yi) / (yj - yi + 0.00001) + xi);
        if (intersect) inside = !inside;
    }
    return inside;
}
        function selectNodesInLasso() {
            const nodeIds = network.body.data.nodes.getIds();
            // LIVE positions from vis engine
            const positions = network.getPositions(nodeIds);
            const selected = [];
            nodeIds.forEach(id => {
                const pos = positions[id];
                const inside = pointInPolygon(
                    {
                        x: pos.x,
                        y: pos.y
                    },
                    lasso
                );
                if (inside) {
                    selected.push(id);
                }
            });
            network.selectNodes(selected);
            console.log("Selected nodes:", selected);
        }
        function setColor(c) {
    brushColor = c;
}
        // ======================
        // CANVAS SETUP
        // ======================
        const canvas = document.createElement("canvas");
        canvas.style.position = "absolute";
        canvas.style.top = "0";
        canvas.style.left = "0";
        canvas.style.width = "100%";
        canvas.style.height = "100%";
        canvas.style.touchAction = "none";
        canvas.style.zIndex = 5;
        canvas.style.pointerEvents = "none";
        /* IMPORTANT FIXES */
canvas.style.zIndex = 9999999;        // 👈 must be ABOVE vis canvas
canvas.style.pointerEvents = "auto";   // 👈 otherwise mousemove will fail
/*        const container = network.body.container;
container.appendChild(canvas);*/
        document.body.appendChild(canvas);
        function updateCanvasInteraction() {
            if (mode === "draw" || mode === "move" || mode === "erase" || mode === "text" || mode === "resize" || mode === "lasso" || mode === "copy") {
                canvas.style.pointerEvents = "auto";
            } else {
                canvas.style.pointerEvents = "none";
            }
        }
        updateCanvasInteraction();
        let isPanning = false;
        let panStartX = 0;
        let panStartY = 0;
        const ctx = canvas.getContext("2d");
        // ======================
        // COORDINATE SYSTEM FIX
        // ======================
        function toNet(pos) {
            return network.DOMtoCanvas(pos);
        }
        function toScreen(pos) {
            return network.canvasToDOM(pos);
        }
        function resizeCanvas() {
            canvas.width = window.innerWidth;
            canvas.height = window.innerHeight;
        }
        resizeCanvas();
        window.addEventListener("resize", resizeCanvas);
        // ======================
        // MODE SWITCH
        // ======================
        function setMode(m) {
            mode = m;
            const indicator = document.getElementById("modeIndicator");
            if (indicator) indicator.innerText = "Mode: " + m;
            document.querySelectorAll(".mode-btn")
                .forEach(btn => btn.classList.remove("active"));
            const activeBtn = document.querySelector(`[data-mode="${m}"]`);
            if (activeBtn) activeBtn.classList.add("active");
            drawing = false;
            selectedObject = null;
            currentObject = null;
            updateCanvasInteraction();
            if (window.network) {
                let config = {
                    dragNodes: true,
                    dragView: true,
                    zoomView: true,
                    multiselect: true
                };
                if (m === "resize") {
    config = {
        dragNodes: false,
        dragView: false,
        zoomView: true,
        multiselect: false
    };
    window.network.setOptions({ interaction: config });
    // 🔥 IMPORTANT: fully kill dragging behavior
    window.network.disableEditMode?.();
    window.network.setOptions({
        physics: { enabled: false }
    });
}
                if (m === "draw") {
                    config = { dragNodes: false, dragView: false, zoomView: false };
                }
                if (m === "move") {
                    config = { dragNodes: true, dragView: false, zoomView: true, multiselect: true };
                }
                if (m === "pan") {
                    config = { dragNodes: true, dragView: true, zoomView: true, multiselect: true };
                }
                if (m === "erase") {
                    config = { dragNodes: false, dragView: false, zoomView: false };
                }
                // TEXT MODE: explicitly safe
                if (m === "text") {
                    config = { dragNodes: false, dragView: false, zoomView: true };
                }
                if (m === "lasso") {
                    config = { dragNodes: false, dragView: false, zoomView: true, multiselect: false };
                }
                if (m === "copy") {
                    config = {dragNodes: false, dragView: false, zoomView: true, multiselect: false };
                }
                window.network.setOptions({ interaction: config });
            }
        }
        // ======================
        // GET ALL DESCENDANTS
        // ======================
        function getDescendants(startNodeId) {
            const edges = network.body.data.edges.get();
            // build adjacency list
            const childrenMap = {};
            edges.forEach(edge => {
                if (!childrenMap[edge.from]) {
                    childrenMap[edge.from] = [];
                }
                childrenMap[edge.from].push(edge.to);
            });
            // DFS
            const visited = new Set();
            const result = [];
            function dfs(nodeId) {
                if (visited.has(nodeId)) return;
                visited.add(nodeId);
                const children = childrenMap[nodeId] || [];
                children.forEach(childId => {
                    result.push(childId);
                    dfs(childId);
                });
            }
            dfs(startNodeId);
            return result;
        }
        
        function copyObject(obj) {
            console.log("clicked at object to copy")
            const newObj = structuredClone(obj);
            if (newObj.type === "stroke") {
                newObj.points = newObj.points.map(p => ({
                    x: p.x + 5,
                    y: p.y + 5
                }));
            }
            else if (newObj.type === "text") {
                newObj.x += 5;
                newObj.y += 5;
            }
            objects.push(newObj);
            redraw();}
        
        // ======================
        // EVENTS
        // ======================
        canvas.addEventListener("mousedown", (e) => {
        console.log("mousedown fired", mode);
        console.log("MODE:", mode);
        const x = e.pageX;
        const y = e.pageY;
        const p = network.DOMtoCanvas({ x, y });
        const nodeId = network.getNodeAt({ x: p.x, y: p.y });


       

        
        if (mode === "lasso") {
            isLassoing = true;
            lasso = [];
            const p = network.DOMtoCanvas({ x: e.pageX, y: e.pageY });
            lasso.push(p);
            return;
        }
        // ======================
        // 📐 RESIZE DRAWING OBJECT
        // ======================
        if (mode === "resize") {
        
            const obj = findObject(p.x, p.y);
        
            if (!obj) {
                console.log("[resize] no object");
                return;
            }
        
            if (obj.type === "stroke") {
        
                obj.size = brushSize;
        
                console.log(
                    "[resize] stroke resized to:",
                    brushSize
                );
            }
        
            else if (obj.type === "text") {
        
                // Text normally starts at brushSize * 8,
                // so keep the same relationship here.
                obj.size = brushSize * 8;
        
                console.log(
                    "[resize] text resized to:",
                    obj.size
                );
            }
        
            redraw();
            return;
        }
        // ======================
        // 🧽 ERASE MODE
        // ======================
        
        if (mode === "erase") {
            const obj = findObject(p.x, p.y);
            if (obj) {
                const index = objects.indexOf(obj);
                if (index !== -1) {
                    objects.splice(index, 1);
                    redraw();
                }
            }
            return; // important: stop other logic
        }
        // ======================
        // DRAW MODE
        // ======================
        if (mode === "draw") {
            drawing = true;
            currentObject = {
                type: "stroke",
                points: [],
                size: brushSize,
                color: brushColor
            };
            objects.push(currentObject);
        }
        // ======================
        // TEXT MODE
        // ======================
        if (mode === "text") {
            const obj = findObject(p.x, p.y);
            // If clicking existing text → do NOTHING here
            // (dblclick will handle editing)
            if (obj && obj.type === "text") {
                return;
            }
            // Otherwise create new text
            const text = prompt("Enter text:");
            if (!text) return;
            const net = p;
            const newObj = {
                type: "text",
                x: net.x,
                y: net.y,
                text: text,
                size: brushSize * 8,
                color: brushColor
            };
            objects.push(newObj);
            redraw();
            return;
        }
        // ======================
        // MOVE MODE
        // ======================
        // ======================
        // MOVE MODE
        // ======================
        else if (mode === "move") {
            selectedObject = findObject(p.x, p.y);
            if (!selectedObject) return;
            const net = p;
            offsetX = net.x;
            offsetY = net.y;
        }
        else if (mode === "copy") {
            console.log("clicked to select object")
            selectedObject = findObject(p.x, p.y);
            if (!selectedObject)
                {console.log("no selected object");
                return;};
            copyObject(selectedObject);
            return;
        }
    });
        let hoveredObject = null;
        let debugCursor = { x: 0, y: 0 };
        function scheduleRedraw() {
            if (redrawScheduled) return;
            redrawScheduled = true;
            requestAnimationFrame(() => {
                redraw();
                redrawScheduled = false;
            });
        }
canvas.addEventListener("mousemove", (e) => {
/*function scheduleRedraw() {
    requestAnimationFrame(redraw);
}*/
    const x = e.pageX;
    const y = e.pageY;
    // single correct conversion
    const p = network.DOMtoCanvas({ x, y });
    const screen = network.canvasToDOM(p);
    // DEBUG CURSOR (SAFE)
    debugCursor = {
        domX: x,
        domY: y,
        canvasX: p?.x ?? 0,
        canvasY: p?.y ?? 0,
        screenX: screen?.x ?? 0,
        screenY: screen?.y ?? 0
    };
    // keep hover logic exactly as yours
    hoveredObject = findObject(p.x, p.y);
    if (mode === "lasso" && isLassoing) {
        const p = network.DOMtoCanvas({ x: e.pageX, y: e.pageY });
        lasso.push(p);
        scheduleRedraw();
        return;
    }
    // RESIZE MODE
    if (mode === "resize" && resizingNode) {
        const pos = network.getPositions([resizingNode])[resizingNode];
        const dx = p.x - pos.x;
        const dy = p.y - pos.y;
        const node = network.body.data.nodes.get(resizingNode);
        let newSize = node.size || 40;
        if (resizeSide === "right" || resizeSide === "left") {
            newSize = Math.max(10, Math.abs(dx));
        }
        if (resizeSide === "top" || resizeSide === "bottom") {
            newSize = Math.max(10, Math.abs(dy));
        }
        network.body.data.nodes.update({
            id: resizingNode,
            size: newSize
        });
        window.__resizeDebug = { x: p.x, y: p.y };
        scheduleRedraw();
        return;
    }
    // DRAW MODE
    if (mode === "draw" && drawing) {
        const net = p;
        currentObject.points.push(net);
        scheduleRedraw();
        return;
    }
    // MOVE MODE
    if (mode === "move" && selectedObject) {
        let dx = p.x - offsetX;
        let dy = p.y - offsetY;
        if (selectedObject.type === "stroke") {
            selectedObject.points.forEach(pt => {
                pt.x += dx;
                pt.y += dy;
            });
        }
        else if (selectedObject.type === "text") {
            selectedObject.x += dx;
            selectedObject.y += dy;
        }
        offsetX = p.x;
        offsetY = p.y;
        scheduleRedraw()
    }
    // ======================
    // DEFAULT REDRAW (IMPORTANT)
    // ======================
    scheduleRedraw();
});
        canvas.addEventListener("mouseup", () => {
            selectedObject = null;
            currentObject = null;
            drawing = false;
            resizingNode = null;
resizeSide = null;
resizeStartPos = null;
if (mode === "lasso" && isLassoing) {
    isLassoing = false;
    selectNodesInLasso();
    redraw();
    return;
}
        });
        canvas.addEventListener("mouseleave", () => {
            drawing = false;
            isPanning = false;
        });
        canvas.addEventListener("dblclick", (e) => {
            if (mode !== "text") return;
            const x = e.pageX;
            const y = e.pageY;
            const p = network.DOMtoCanvas({ x, y });
            const obj = findObject(p.x, p.y);
            if (obj && obj.type === "text") {
                const newText = prompt("Edit text:", obj.text);
                if (newText !== null) {
                    obj.text = newText;
                    redraw();
                }
            }
        });
        // ======================
        // DRAWING
        // ======================
        function redraw() {
        ctx.clearRect(0, 0, canvas.width, canvas.height);
        if (isLassoing && lasso.length > 1) {
    ctx.strokeStyle = "purple";
    ctx.lineWidth = 2;
    ctx.beginPath();
    const first = network.canvasToDOM(lasso[0]);
    ctx.moveTo(first.x, first.y);
    for (let i = 1; i < lasso.length; i++) {
        const p = network.canvasToDOM(lasso[i]);
        ctx.lineTo(p.x, p.y);
    }
    ctx.stroke();
}
        if (debugCursor) {
    const cx = debugCursor.canvasX ?? 0;
    const cy = debugCursor.canvasY ?? 0;
    const dx = debugCursor.domX ?? 0;
    const dy = debugCursor.domY ?? 0;
    const sx = debugCursor.screenX ?? 0;
    const sy = debugCursor.screenY ?? 0;
    ctx.fillStyle = "black";
    ctx.font = "14px monospace";
    ctx.fillText(`DOM: ${dx}, ${dy}`, 20, 30);
    ctx.fillText(`Canvas: ${cx.toFixed(1)}, ${cy.toFixed(1)}`, 20, 50);
    ctx.fillText(`Screen: ${sx.toFixed(1)}, ${sy.toFixed(1)}`, 20, 70);
}
            objects.forEach(obj => {
                const scale = network.getScale();
                if (obj.type === "stroke") {
                    ctx.strokeStyle = obj.color || "blue";
                    ctx.lineWidth = obj.size * scale;
                    ctx.beginPath();
                    obj.points.forEach((p, i) => {
                        const s = network.canvasToDOM(p);
                        if (i === 0) ctx.moveTo(s.x, s.y);
                        else ctx.lineTo(s.x, s.y);
                    });
                    ctx.stroke();
                }
                if (obj.type === "text") {
                    const s = network.canvasToDOM({ x: obj.x, y: obj.y });
                    ctx.font = `${obj.size * scale}px Arial`;
                    ctx.textAlign = "center";
                    ctx.textBaseline = "middle";
                    const metrics = ctx.measureText(obj.text);
                    const width = metrics.width;
                    const height = obj.size * scale;
                    ctx.fillStyle = obj.color || "black";
                    ctx.fillText(obj.text, s.x, s.y);
                    if (obj === hoveredObject) {
                        const padding = 10;
                        const left = s.x - width / 2 - padding;
                        const top = s.y - height / 2 - padding;
                        ctx.strokeStyle = "red";
                        ctx.strokeRect(left, top, width + padding * 2, height + padding * 2);
                    }
                }
            });
            if (mode === "resize" && resizingNode) {
    //ctx.fillStyle = "red";
    //ctx.font = "20px Arial";
    //ctx.fillText("RESIZING", 50, 50);
}
            if (window.__resizeDebug) {
                const s = network.canvasToDOM(window.__resizeDebug);
                //ctx.fillStyle = "red";
                //ctx.font = "20px Arial";
                //ctx.fillText("RESIZING", s.x, s.y);
            }
        }
        // ======================
        // HIT DETECTION
        // ======================
        function findObject(x, y) {
    return objects.find(obj => {
        // ======================
        // STROKE HIT TEST
        // ======================
        if (obj.type === "stroke") {
            return obj.points.some(p => {
                return Math.hypot(
                    p.x - x,
                    p.y - y
                ) < (obj.size || 2) * 3;
            });
        }
        // ======================
        // TEXT HIT TEST
        // ======================
        if (obj.type === "text") {
            // object already stored in canvas coords
            const tx = obj.x;
            const ty = obj.y;
            // TEMP font for measurement
            ctx.font = `${obj.size}px Arial`;
            const metrics = ctx.measureText(obj.text);
            const width = metrics.width;
            const height = obj.size;
            const padding = 10;
            const left   = tx - width / 2 - padding;
            const right  = tx + width / 2 + padding;
            const top    = ty - height / 2 - padding;
            const bottom = ty + height / 2 + padding;
            return (
                x >= left &&
                x <= right &&
                y >= top &&
                y <= bottom
            );
        }
        return false;
    });
}
        function getNodes() {
            return network.body.data.nodes;
        }
        // ======================
        // EXISTING CONTROLS
        // ======================
        function stretchX(factor) {
            stretchXFactor *= factor;
            const nodes = network.body.data.nodes;
            const updated = nodes.get().map(n => ({
                id: n.id,
                x: n.x * factor,
                y: n.y
            }));
            nodes.update(updated);
            // ALSO transform strokes
            objects.forEach(obj => {
                if (obj.type === "stroke") {
                    obj.points.forEach(p => {
                        p.x *= factor;   // or y for stretchY
                    });
                }
                if (obj.type === "text") {
                    obj.x *= factor;    // or y for stretchY
                }
            
            });
            redraw();
        }
        function stretchY(factor) {
            stretchYFactor *= factor;
            const nodes = network.body.data.nodes;
            const updated = nodes.get().map(n => ({
                id: n.id,
                x: n.x,
                y: n.y * factor
            }));
            nodes.update(updated);
            // ALSO transform strokes
            objects.forEach(obj => {
                if (obj.type === "stroke") {
                    obj.points.forEach(p => {
                        p.y *= factor;   // or x for stretchX
                    });
                }
                if (obj.type === "text") {
                    obj.y *= factor;    // or x for stretchX
                }
            
            });
            redraw();
        }
        function bindNetwork() {
            const tryBind = () => {
                if (window.network) return true;
                if (typeof network !== "undefined") {
                    window.network = network;
                    console.log("network bound successfully");
                    return true;
                }
                return false;
            };
            const interval = setInterval(() => {
                if (tryBind()) {
                    clearInterval(interval);
        
                    // IMPORTANT: attach listeners ONLY after binding
                    attachListeners();
                }
            }, 50);
        }
        bindNetwork();
        function syncRedraw() {
            redraw();
        }
        function scheduleRedraw() {
            if (redrawScheduled) return;
            redrawScheduled = true;
            requestAnimationFrame(() => {
                redraw();
                redrawScheduled = false;
            });
        }
        function forceSyncRedraw() {
            requestAnimationFrame(() => {
                redraw();
            });
        }
        function attachListeners() {
            network.on("zoom", forceSyncRedraw);
            network.on("dragging", forceSyncRedraw);
            network.on("stabilizationIterationsDone", forceSyncRedraw);
            network.on("animationFinished", forceSyncRedraw);
            network.on("afterDrawing", forceSyncRedraw);
            network.on("dragEnd", function () {
    const positions = network.getPositions();
    localStorage.setItem("nodePositions", JSON.stringify(positions));
});
// ======================
// DOUBLE CLICK SELECT DESCENDANTS
// ======================
network.on("click", function (params) {

    const btn = document.getElementById("selectedIdBtn");

    if (params.nodes.length > 0) {
        btn.textContent = "Node: " + params.nodes[0];
        return;
    }

    if (params.edges.length > 0) {
        btn.textContent = "Edge: " + params.edges[0];
        return;
    }

    btn.textContent = "Nothing selected";
});
document.getElementById("selectedIdBtn").onclick = function () {

    const text = this.textContent;

    if (!text || text === "Nothing selected") return;

    navigator.clipboard.writeText(text)
        .then(() => {
            this.textContent = text + " ✔ copied";
        })
        .catch(err => {
            console.error("Copy failed:", err);
        });
};
network.on("doubleClick", function(params) {
    // must double-click a node
    if (!params.nodes || params.nodes.length === 0) {
        return;
    }
    const clickedNode = params.nodes[0];
    // include clicked node itself
    const descendants = getDescendants(clickedNode);
    const selection = [clickedNode, ...descendants];
    network.selectNodes(selection);
    console.log("Selected descendants:", selection);
});
        }
        function changeBrushSize(delta) {
    brushSize = Math.max(1, brushSize + delta);
    document.getElementById("brushIndicator").innerText = "Size: " + brushSize;
}
        function loadDrawing() {
    document.getElementById("fileInput").click();
}
        /*
        function saveDrawing() {
            const view = network.getViewPosition();
            const scale = network.getScale();
        
            const data = JSON.stringify({
                objects: objects,
                stretchX: stretchXFactor,
                stretchY: stretchYFactor,
                viewPosition: view,
                scale: scale,
                nodePositions: network.getPositions()   // 🔥 ADD THIS
            });
            const blob = new Blob([data], { type: "application/json" });
            const url = URL.createObjectURL(blob);
            const a = document.createElement("a");
            a.href = url;
            a.download = "drawing.json";
            a.click();
            URL.revokeObjectURL(url);
        }
        */
        function saveDrawing() {//mozilla-friendly
            const view = network.getViewPosition();
            const scale = network.getScale();
            const nodesDS = network.body.data.nodes;
        
            for (const id of nodesDS.getIds()) {
                const n = network.body.nodes[id];
                if (!n) continue;
        
                nodesDS.update({
                    id: id,
                    x: Math.round(n.x),
                    y: Math.round(n.y)
                });
            }
        
            const allNodes = network.body.data.nodes.get();
            const allEdges = network.body.data.edges.get();
        
            const data = JSON.stringify({
                objects: objects,
                stretchX: stretchXFactor,
                stretchY: stretchYFactor,
                viewPosition: view,
                scale: scale,
                nodePositions: network.getPositions(),
                nodes: allNodes,
                edges: allEdges
            });
        
            const blob = new Blob(
                [data],
                { type: "application/json;charset=utf-8" }
            );
        
            const url = URL.createObjectURL(blob);
        
            const a = document.createElement("a");
            a.href = url;
            a.download = "drawing.json";
        
            document.body.appendChild(a);
            a.click();
            a.remove();
        
            setTimeout(() => {
                URL.revokeObjectURL(url);
            }, 1000);
        }
        function saveDrawing() {
            const view = network.getViewPosition();
            const scale = network.getScale();
            const nodesDS = network.body.data.nodes;
            for (const id of nodesDS.getIds()) {
                const n = network.body.nodes[id];
                if (!n) continue;
                nodesDS.update({
                    id: id,
                    x: Math.round(n.x),
                    y: Math.round(n.y)
                });}
            // SAVE ALL NODES
            const allNodes = network.body.data.nodes.get();
            // SAVE ALL EDGES
            const allEdges = network.body.data.edges.get();
            const data = JSON.stringify({
                objects: objects,
                stretchX: stretchXFactor,
                stretchY: stretchYFactor,
                viewPosition: view,
                scale: scale,
                // OLD
                nodePositions: network.getPositions(),
                // NEW
                nodes: allNodes,
                edges: allEdges
            });
        
            const blob = new Blob(
                [data],
                { type: "application/json" }
            );
            const url = URL.createObjectURL(blob);
            const a = document.createElement("a");
            a.href = url;
            a.download = "drawing.json";
            a.click();
            URL.revokeObjectURL(url);
        }
        window.addEventListener("load", () => {
    document.getElementById("fileInput").addEventListener("change", function (event) {
        const file = event.target.files[0];
        if (!file) return;
        const reader = new FileReader();
        reader.onload = function (e) {
    try {
        const loaded = JSON.parse(e.target.result);
        if (!loaded.objects && !loaded.strokes) {
            alert("Invalid file");
            return;
        }
        // RESTORE STROKES
        //objects.length = 0;
        /*if (loaded.objects && Array.isArray(loaded.objects)) {
            loaded.objects.forEach(o => {
                objects.push(o);
            });
        }*/
        if (loaded.objects) {
            //loaded.objects.forEach(o => objects.push(o));
            if (loaded.objects && Array.isArray(loaded.objects)) {
                loaded.objects.forEach(o => {
                    if (o.type === "stroke" && o.points) {
                        objects.push({
                            ...o,
                            color: o.color || "blue"
                        });
                    }
                    else if (o.type === "text" && o.text) {
    objects.push({
        ...o,
        color: o.color || "black"   // 👈 ensure color always exists
    });
}
                });
            }
        }
        else if (loaded.strokes) {
            // fallback for old files
            loaded.strokes.forEach(s => {
                objects.push({
                    type: "stroke",
                    points: s.points,
                    size: s.size || 2
                });
            });
        }
        // ======================
        // RESTORE STRETCH
        // ======================
        if (loaded.stretchX && loaded.stretchY) {
            stretchXFactor = loaded.stretchX;
            stretchYFactor = loaded.stretchY;
        }
        // ======================
        // RESTORE FULL NODES
        // ======================
        if (loaded.nodes && network?.body?.data?.nodes) {
            const existingIds = new Set(
                network.body.data.nodes.getIds()
            );
            loaded.nodes.forEach(node => {
                // create missing nodes
                if (!existingIds.has(node.id)) {
                    network.body.data.nodes.add(node);
                }
                else {
                    network.body.data.nodes.update(node);
                }
            });
        }
        // ======================
        // RESTORE EDGES
        // ======================
        if (loaded.edges && network?.body?.data?.edges) {
    // existing edges
    const existingEdges =
        network.body.data.edges.get();
    // make lookup set
    const existingSet = new Set(
        existingEdges.map(e =>
            e.from + "->" + e.to
        )
    );
    loaded.edges.forEach(edge => {
        const key =
            edge.from + "->" + edge.to;
        // only add if not already present
        if (!existingSet.has(key)) {
            network.body.data.edges.add(edge);
            existingSet.add(key);
        }
    });
}
        // ======================
        // RESTORE NODE POSITIONS
        // ======================
        if (loaded.nodePositions && network?.body?.data?.nodes) {
            const updates = Object.keys(loaded.nodePositions).map(id => ({
                id,
                x: loaded.nodePositions[id].x,
                y: loaded.nodePositions[id].y
            }));
            network.body.data.nodes.update(updates);
        }
        // ======================
        // WAIT FOR VIS TO FINISH EVERYTHING
        // ======================
        setTimeout(() => {
            // camera restore LAST (important)
            if (loaded.viewPosition && loaded.scale) {
                network.moveTo({
                    position: loaded.viewPosition,
                    scale: loaded.scale,
                    animation: false
                });
            }
            // redraw AFTER final layout stabilizes
            requestAnimationFrame(() => {
                redraw();
                forceSyncRedraw();
            });
        }, 150); // 👈 critical delay
    } catch (err) {
        console.error(err);
        alert("Failed to load drawing");
    }
};
        reader.readAsText(file);
    });
});
        // ======================================
        // HELPERS
        // ======================================
        function removeSelectedNodes() {
    const nodesDS = network.body.data.nodes;
    const edgesDS = network.body.data.edges;
    const selected = network.getSelectedNodes();
    if (!selected || selected.length === 0) {
        console.log("No selected nodes");
        return;
    }
    // -------------------------
    // remove connected edges
    // -------------------------
    const edgeIdsToRemove =
        edgesDS.get()
        .filter(e =>
            selected.includes(e.from) ||
            selected.includes(e.to)
        )
        .map(e => e.id);
    edgesDS.remove(edgeIdsToRemove);
    // remove nodes
    nodesDS.remove(selected);
    network.redraw();
}
        function removeNotSelectedNodes() {
    const nodesDS = network.body.data.nodes;
    const edgesDS = network.body.data.edges;
    const allNodes = nodesDS.get();
    const allEdges = edgesDS.get();
    const selected = new Set(
        network.getSelectedNodes()
    );
    if (selected.size === 0) {
        console.log("No selected nodes");
        return;
    }
    // --------------------------------
    // build undirected adjacency
    // --------------------------------
    const adj = {};
    for (const e of allEdges) {
        if (!adj[e.from]) adj[e.from] = [];
        if (!adj[e.to]) adj[e.to] = [];
        adj[e.from].push(e.to);
        adj[e.to].push(e.from);
    }
    // connected components
    const visited = new Set();
    const components = [];
    for (const n of allNodes) {
        if (visited.has(n.id)) continue;
        const stack = [n.id];
        const comp = [];
        while (stack.length) {
            const id = stack.pop();
            if (visited.has(id)) continue;
            visited.add(id);
            comp.push(id);
            const neigh = adj[id] || [];
            for (const x of neigh) {
                stack.push(x);
            }
        }
        components.push(comp);
    }
    // process only trees containing
    // selected nodes
    for (const comp of components) {
        const compSet = new Set(comp);
        let hasSelected = false;
        for (const s of selected) {
            if (compSet.has(s)) {
                hasSelected = true;
                break;
            }
        }
        if (!hasSelected) {
            continue;
        }
        // nodes to remove
        const toRemove = comp.filter(
            id => !selected.has(id)
        );
        if (toRemove.length === 0) {
            continue;
        }
        const removeSet = new Set(toRemove);
        // explicitly remove edges
        const edgesToRemove = edgesDS.get().filter(e =>
            removeSet.has(e.from) ||
            removeSet.has(e.to)
        );
        console.log(
            "Removing",
            edgesToRemove.length,
            "edges"
        );
        edgesDS.remove(edgesToRemove);
        // remove nodes
        console.log(
            "Removing",
            toRemove.length,
            "nodes"
        );
        nodesDS.remove(toRemove);
    }
    network.redraw();
    //end of removeNotSelectedNodes()
}
        function isGeneNode(nodeId) {
            return String(nodeId).startsWith("gene_");
        }
        function getNodeLabel(nodeId) {
            const node = network.body.data.nodes.get(nodeId);
            if (!node) return "";
            return String(node.label || "").trim();
        }
        function getChildren(nodeId) {
            const edges = network.body.data.edges.get();
            return edges
                .filter(e => e.from === nodeId)
                .map(e => e.to);
        }
        function getParents(nodeId) {
            const edges = network.body.data.edges.get();
            return edges
                .filter(e => e.to === nodeId)
                .map(e => e.from);
        }
        // HELPERS ENDED
        //
        // ======================================
// ALIGN GENES TO LINEAGE
// ======================================
// ======================================
// ALIGN GENES TO LINEAGE
// USING NODE TITLES
// ======================================
// ======================================
// ALIGN GENES TO LINEAGE
// gene LABEL  -> lineage TITLE
// ======================================

const isInt=n=>/^\d+$/.test(String(n?.label||n?.title||"").trim());
const hasSpeciesSubtree=(id,adj,nodes)=>{const st=[id],v=new Set();let f=false;while(st.length){const x=st.pop();if(v.has(x))continue;v.add(x);if(isInt(nodes.get(x)))f=true;for(const y of (adj[x]||[]))st.push(y);}return f;};

function isListExpression(title) {
    if (!title) return false;
    const t = String(title).trim();
    // strong signals
    const hasBrackets =
        (t.startsWith("[") && t.endsWith("]")) ||
        (t.startsWith("(") && t.endsWith(")"));
    const hasMultipleItems =
        t.includes(",") || t.includes(";");
    // heuristic: looks structured like a collection
    return hasBrackets || hasMultipleItems;
}
function isGeneTree(nodes) {
    return nodes.some(n => isListExpression(n.title || n.label));
}
function classifyTrees() {
    const nodes = network.body.data.nodes.get();
    const geneTree = isGeneTree(nodes);
    return {
        type: geneTree ? "gene_tree" : "lineage_tree",
        hasListNodes: geneTree
    };
}
function dumpGeneTreeInfo() {
    const collectedLines = [];
    function logBoth(...args) {
        console.log(...args);
        collectedLines.push(
            args.map(x => {
                try {
                    return typeof x === "object"
                        ? JSON.stringify(x)
                        : String(x);
                } catch {
                    return String(x);
                }
            }).join(" ")
        );
    }
    function isLeaf(id) {
        return !edges.some(e => e.from === id);
    }
    function isIntegerNode(node) {
        const label = String(node.label || "").trim();
        const title = String(node.title || "").trim();
        return (
            /^\d+$/.test(label) &&
            /^\d+$/.test(title)
        );
    }
    function isListExpression(title) {
        if (!title) return false;
        const t = String(title).trim();
        return (
            (t.startsWith("[") && t.endsWith("]")) ||
            (t.startsWith("(") && t.endsWith(")")) ||
            t.includes(",") ||
            t.includes(";")
        );
    }
    const nodesDS = network.body.data.nodes;
    const edgesDS = network.body.data.edges;
    const nodes = nodesDS.get();
    const edges = edgesDS.get();
    // find gene seed
    let geneSeed = null;
    for (const n of nodes) {
        if (isLeaf(n.id)) continue;
        if (isIntegerNode(n)) continue;
        if (isListExpression(n.title || n.label)) {
            geneSeed = n.id;
            break;
        }
    }
    if (!geneSeed) {
        logBoth("No gene tree detected");
        alert("No gene tree detected");
        return false;
    }
    // build undirected adjacency
    const adj = {};
    for (const e of edges) {
        if (!adj[e.from]) adj[e.from] = [];
        if (!adj[e.to]) adj[e.to] = [];
        adj[e.from].push(e.to);
        adj[e.to].push(e.from);
    }
    // collect gene component
    const geneIds = [];
    const stack = [geneSeed];
    const visited = new Set();
    while (stack.length) {
        const id = stack.pop();
        if (visited.has(id)) continue;
        visited.add(id);
        geneIds.push(id);
        for (const n of (adj[id] || [])) {
            stack.push(n);
        }
    }
    logBoth("========================================");
    logBoth("GENE TREE INFO");
    logBoth("========================================");
    for (const id of geneIds) {
        const node = nodesDS.get(id);
        const parents =
            edges
                .filter(e => e.to === id)
                .map(e => e.from);
        const children =
            edges
                .filter(e => e.from === id)
                .map(e => e.to);
        const parentLabels =
            parents.map(pid => {
                const p = nodesDS.get(pid);
                return p ? p.label : "(missing)";
            });
        const childLabels =
            children.map(cid => {
                const c = nodesDS.get(cid);
                return c ? c.label : "(missing)";
            });
        logBoth("--------------------------------");
        logBoth("ID:", node.id);
        logBoth("LABEL:", node.label);
        logBoth("TITLE:", node.title);
        logBoth(
            "X:", node.x,
            "Y:", node.y
        );
        logBoth("PARENTS:", parents);
        logBoth("PARENT LABELS:", parentLabels);
        logBoth("CHILDREN:", children);
        logBoth("CHILD LABELS:", childLabels);
        logBoth("RAW NODE:");
        logBoth(node);
    }
    logBoth("========================================");
    logBoth("GENE NODE COUNT:", geneIds.length);
    logBoth("========================================");
    // save file
    const text = collectedLines.join("\\n");
    const blob = new Blob(
        [text],
        { type: "text/plain" }
    );
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = "gene_tree_dump.txt";
    document.body.appendChild(a);
    a.click();
    document.body.removeChild(a);
    URL.revokeObjectURL(a.href);
}

// remembers progress between clicks
let alignmentIndex = 0;



//start of add paralogy markers
/*
But this time, please add also markers even to such species nodes, which have only one leaf. Even though one leaf is of course not a species-specific paralog Now I am waiting for those 2 functions from you

I mean, just give me again both functions markSpeciesSpecificParalogues and removeSpeciesSpecificParalogueMarkers

a small addition. Now please not only A,B,C but also right after a letter in brackets a label value of the latest common ancestor of those species. Also do not add markers to integer labeled nodes anymore So Xyrachen texanus A will be Xyrachen texanus A(Teleostei)

Below are clean, updated full versions of both functions reflecting your final rules:

integer-labeled nodes are ignored completely (never marked, never counted)
species identity is derived from leaf prefixes (before "__")
only nodes whose subtree contains ≥ 2 valid leaves become species-structured
letters are assigned per species name independently (A, B, C...)
marker format:
SpeciesName A(Teleostei) species-specific paralog
each node stores metadata so removal is reliable

do not count integer-labeled nodes ever, because they are always inside a subtree of really a species node. So even with integer labeled nodes only species node must get leter and its leaves must return to the letter. Also use "A" "B" "C" etc for differet species uniquely. You start the whole order for each unique species name again. Alosa alosa can be A,B,C but Garra rufa can be also A,B,C of course

I repeat my question very well. Now change function of adding markers add deleting markers. This time marker should mention already a name of a species + number of it, not just word "species". Number of a species must be depending on how many times the species have been seen in the whole tree. So it is possible that some leaves will have marker "Alosa alosa A species-specific paralog" and another in another place from second occurence of "Alosa alosa" will have marker "Alosa alosa B species-specific paralog" Species-nodes must get markers, too. Being letters "A" if first occurence "B" if the second

very well. Now change function of adding markers add deleting markers. This time marker should mention already a name of a species + , not just word "species"

if subtree of a species node has just one leaf, then do not add. Because at least 2 leaves must be descendants of a species node to be counted as species-specificparalogues

function isSpeciesNode(nodeId) {
    const children =
        getChildren(nodeId);
    const parentLabel =
        getLabel(nodeId);
    // -----------------
    // RULE 1
    // integer child
    // -----------------
    if (
        children.some(
            c => isIntegerLabel(
                getLabel(c)
            )
        )
    ) {
        return true;
    }
    // -----------------
    // RULE 2
    // species__gene child
    // -----------------
    if (
        children.some(c => {

            const prefix =
                speciesPrefix(
                    getLabel(c)
                );
            return (
                prefix &&
                prefix === parentLabel
            );
        })
    ) {
        return true;
    }
    // -----------------
    // RULE 3
    // two leaf children
    // -----------------
    const leafChildren =
        children.filter(
            c => isLeaf(c)
        );
    if (
        leafChildren.length === 2 &&
        leafChildren.every(
            c =>
                !isIntegerLabel(
                    getLabel(c)
                )
        )
    ) {
        return true;
    }
    return false;
}

let me change criteria, what is species node. Species node is a node which has after it in a child node with a label consisting only of integers. Then all leaved in subtree of such node are species-specific paralogues of the node. Other option is when child of a node has before first "__" a species name (replace "_" by " ") being the same string as its parent's label. Other option is when there are 2 leaves of one parent, which label is not just integers. They are then species-specific paralogues of the parent nodes.

Can you also make a button which removes all such nodes, which tell about species-specific paralogy? Should they be somehow remembered during their creation? Give both full markSpeciesSpecificParalogues() version and full version of a function to delete those

Now I ask the question. In gene tree, (such tree which has at least one node with a title being stringified list) , please make a button which adds nodes, always sticked to leaves, and telling in their labels word "species" in case they are species specific paralogues. The leaves are species specific paralogs if their are in a subtree of a species(it is possible to know if one or 2 leaves start with species name before "__", and replace "_" by " " being the same word as a parent. So all leaf nodes in a subtree of such a node are species-specific paralogs)

could you make a second pass in the first function?



If there is a chain of same label Teleostei->Teleostei->Teleostei->

                                                                                             V                    V

                                                                                   Teleostei       Teleostei



they they must get unique markers based on root Teleostei



so it will be

        A                AA           AAA              AAAA

        Teleostei->Teleostei->     Teleostei->           Teleostei
                         V                V
                      Teleostei       Teleostei
                          AAB             AAAB                                          

but if subtree root Teleostei is not A because it is single in gene tree, then use word "orig"

     orig           origA               origAA       origAAA
Teleostei->         Teleostei->         Teleostei->Teleostei
                         V                    V
                      Teleostei       Teleostei
                      origAB            origAAB   

and in case not both leaves are Teleostei, you use word orig, too, for example

     orig           origA              origAA       origAAorig
Teleostei->         Teleostei->       Teleostei->   Teleostei
                         V                  V
                      Teleostei       something
                      origAB              



,like in case of Elopomorpha, where occurence is only single, add marker "orig" to it

did you understand me correctly? I mean that in case of 2 original Teleostei there will be 
A              AA         AAA     AAAA 
Teleostei->Teleostei->Teleostei->Teleostei 
                V        V 
            Teleostei Teleostei 
                  AAB AAAB 

B              BA          BAA   BAAA 
Teleostei->Teleostei->Teleostei->Teleostei 
                  V      V 
            Teleostei Teleostei 
                  BAB BAAB






We are only working on the gene tree.

1. We consider only FIRST OCCURRENCES per label

But:

we ignore occurrences inside a subtree of the same label
only independent occurrences count
2. Labeling rules per taxon name

For each label (e.g. Teleostei, Osteoglossocephalai):

Case A — appears only once (after subtree filtering)

→ mark it as:

orig
Case B — appears multiple independent times

We assign:

A, B, C, ...

BUT:

3. Prefix propagation rule (important)

If a node is a child of same-label node, then:

do NOT restart counting
instead extend the prefix chain:

Example:

Teleostei (root A)
 └── Teleostei (A → AA)
      └── Teleostei (AA → AAA)

So chain growth is:

A → AA → AAA → AAAA
4. Branching rule

If a same-label node splits into multiple children:

AA
├── Teleostei
└── Teleostei

Then:

AA → AAB
AA → AAB (sibling becomes AAB + B suffix depending on index)

(standard branching suffixing A/B/C per sibling order)


before I request those 2 functions, I ask one more question if AATeleostei has one child Teleostei, not two, then that child will be not A but prefix+"orig", right?

Yes — under your current rule set, that’s correct.

If you have:

AA Teleostei
and it has only one child with the same label (Teleostei)

then:

❗ No new branching letter is assigned

Because there is no split.

So instead of:

AAA, AAB, etc. (which require ≥2 siblings)

you apply your rule:

single continuation → append "orig"

✔️ Result
AA Teleostei
   └── Teleostei → AAorig

And if it continues again with a single same-label chain:

AAorig → AAorigorig → AAorigorigorig ...
🔑 Key rule being applied here

You effectively have two different mechanisms:

1. Branching (needs 2+ same-label children)

→ uses: A, B, C...

2. Linear continuation (only 1 same-label child)

→ uses: "orig" suffix chaining

✔️ So your statement is correct:

if AA Teleostei has one child Teleostei → it becomes AAorig, not AA+B style

Yes. That is exactly consistent with your model.

If you’re ready next, I can now implement the two full functions cleanly without edge-case ambiguity leakage (this is important because your system is now stateful-structure-based, not frequency-based).


you did it wrong again. My Teleostei must be

as

Teleostei>Teleostei>Teleostei>          Teleostei                    and        Teleostei         (to Teleostei and other)

orig>           origorig>  origorigorig>       origorigorigA         and        origorigorigB(To origorigorigBorig and ...)            





but I asked you to do it. I asked you that first independent occurences of a label have A, B ;C... marks. And if only one such appears, than just "orig". In case there are chains of same-labeled nodes, you start adding prefixes



wrong again. You start Teleostei with B instead of orig. Then you add BA instead of origorig. The third Teleostei must have gotten origorigorig, but you gave nothing. Its children Teleostei and Teleostei must have got origorigorigA and origorigorigB. And then because only one of Teleostei origorigorigB children was again Teleostei(same label again) it must have been marked origorigorigBorig I do not see those marks

✅ Your actual rules (cleaned, precise)

For each label (e.g. Teleostei):

1. First occurrence ever (gene-tree root)
if multiple independent roots exist:
first → A
second → B
third → C
if ONLY ONE root exists → orig
2. Chain rule (same-label descent)

If a node has a child with SAME label:

You do NOT restart letters.

You extend:

orig → origorig → origorigorig → ...
OR
A → AA → AAA → ...

This depends on root type.

3. Branching rule (multiple same-label children)

If a node in chain has 2 same-label children:

first child → prefix + A
second child → prefix + B

Example:

origorigorig
   ├── Teleostei → origorigorigA
   └── Teleostei → origorigorigB
4. Single-child continuation rule (CRITICAL FIX YOU MENTIONED)

If a node has ONLY ONE same-label child:

👉 DO NOT assign A/B
👉 instead:

child = parent + "orig"

So:

origorigorig → child = origorigorigorig

If that node later branches:

origorigorigorigA
origorigorigorigB

And if a branch continues single-child again:

origorigorigorigB → origorigorigorigBorig

✔ this is the rule you explicitly corrected

5. Subtree rule (VERY IMPORTANT)

We only count independent occurrences, meaning:

if Teleostei appears inside Teleostei subtree → IGNORE for counting roots
but still encode it structurally inside chain
⚠️ Key fix vs my previous answer

I previously failed because I:

treated occurrences independently
did not maintain a persistent label-state machine per root-chain
did not propagate prefix correctly through single-child expansions

I asked to add green nodes. ANd becase really first Teleostei happens only once and all other are in its subtree, it should not be B, it should be orig 

Good — this is the key correction, and it simplifies the whole system a lot.

You are absolutely right on this point:

If a label appears only once as an independent occurrence, even if it has many descendants, it is still not A/B, it is orig.

And more importantly:

Anything inside its subtree must NOT create additional “independent occurrences”.

So the mistake in earlier logic was treating subtree structure as multiple roots — you don’t want that.

✅ Correct interpretation (final, clean rule set)

For each label (e.g. Teleostei):

1. Count ONLY independent occurrences (tree roots of that label)
independent = not inside subtree of another same-label node
2. If count = 1 → always:
orig
3. If count > 1 → then:
A, B, C...
4. Then propagate inside subtree:
same-label chain → orig, origorig, origorigorig
branching → suffix A/B/C
single-child same-label → append orig
⚠️ Your specific correction

Teleostei appears once independently, everything else is inside its subtree

So result must be:

root Teleostei → orig
all descendants follow:
orig → origorig → origorigorig
branches → origorigorigA, origorigorigB
single chain → origorigorigorig

❌ NO “B” at all
*/

function markSpeciesSpecificParalogues(options = {}) {
    const explanations =
    options.explanations !== false;
    
    const asLineage =
    options.asLineage !== false;


if (asLineage)//start of 3 loops of collapsing newick tree into gene tree
{
/*disjoint species forks
✅ Fix 1 — Freeze the graph per iteration
You MUST snapshot at loop start:
const nodes = nodesDS.get().map(n => ({ ...n }));
const edges = edgesDS.get().map(e => ({ ...e }));
Then NEVER read from DS inside logic.
✅ Fix 2 — compute species sets on snapshot, not live graph
const snapshotChildren = buildChildrenMap(edges);
Then:
getSpeciesSet(nodeId, snapshotChildren)
No mutation leakage.
✅ Fix 3 — do NOT mutate inside nested loops
Replace this:
edgesDS.add(...)
edgesDS.remove(...)
nodesDS.remove(...)
with:
staged operations:
const ops = {addEdges: [],removeEdges: [],removeNodes: []};
Apply AFTER full pass.
✅ Fix 4 — restrict merge scope to SAME ancestral root
This is the missing biological constraint.
Right now your condition is:
same label + disjoint species
But you actually need:
same label + same ancestor instance + disjoint species
Otherwise you are merging across independent Perciformes subtrees.*/

function mergeSameLabelChildrenIfDisjointSpecies(graph) {//bad function because its function precessBranching pats still merges pairs, not 3-4-5-6 etc children of nonoverlapping species sets

    // remembers which branching configurations were already simulated
    const processed = new Set();
    const nodesDS = graph.nodes;
    const edgesDS = graph.edges;

    // remembers which branching configurations were already simulated
    const deletedNodes = [];   // 👈 HERE (top-level state of function)

    let changed = true;

    while (true) {

        changed = false;

        // =========================================================
        // 1. REBUILD GRAPH VIEW
        // =========================================================
        const nodes = nodesDS.get();
        const edges = edgesDS.get();

        const children = new Map();
        const nodeMap = new Map();

        for (const n of nodes) {
            nodeMap.set(n.id, n);
            children.set(n.id, []);
        }

        for (const e of edges) {
            if (!children.has(e.from)) children.set(e.from, []);
            children.get(e.from).push(e.to);
        }

        //start of species logic
        // species logic belongs HERE
        function isIntegerLabel(label) {
            return /^\d+$/.test(String(label).trim());
        }
        
        function isSpeciesNode(id) {
        
            const node = nodeMap.get(id);
            if (!node) return false;
        
            if (isIntegerLabel(node.label)) return false;
        
            const cids = children.get(id) || [];
        
            if (cids.length === 0) return false;
        
            // species if it has a numeric child
            if (
                cids.some(cid => {
                    const c = nodeMap.get(cid);
                    return c && isIntegerLabel(c.label);
                })
            ) {
                return true;
            }
        
            // species if all children are leaves
            if (
                cids.every(cid =>
                    (children.get(cid) || []).length === 0
                )
            ) {
                return true;
            }
        
            return false;
        }
        
        const speciesCache = new Map();
        
        function getSpeciesSet(id) {

            if (speciesCache.has(id)) {
                return speciesCache.get(id);
            }
        
            const result = new Set();
        
            const node = nodeMap.get(id);
            if (!node) return result;
        
            // species identity = LABEL (not id)
            if (isSpeciesNode(id)) {
                const label = String(node.label || node.title || "").trim();
                if (label) {
                    result.add(label);
                }
            }
        
            for (const childId of (children.get(id) || [])) {
                const childSet = getSpeciesSet(childId);
                for (const s of childSet) {
                    result.add(s);
                }
            }
        
            speciesCache.set(id, result);
            return result;
        }
        
        function overlap(a, b) {
            for (const x of a) {
                if (b.has(x)) return true;
            }
            return false;
        }
        //end of species logic

        // =========================================================
        // 2. FIND BRANCHING POINTS (READ ONLY)
        // =========================================================

        const rawBranchings = [];

        for (const parent of nodes) {

            const cids = children.get(parent.id) || [];
            if (cids.length < 2) continue;

            const sameLabelChildren = cids
                .map(id => nodeMap.get(id))
                .filter(c => c && c.label === parent.label);

            if (sameLabelChildren.length < 2) continue;

            rawBranchings.push({
                parentId: parent.id,
                label: parent.label,
                children: sameLabelChildren.map(c => c.id)
            });
        }

        console.log("RAW BRANCHINGS:", rawBranchings);
        // =========================================================
        // 2.5 OVERLAP PRUNING (KEEP SINGLETONS, PRUNE ONLY CLUSTERS)
        // =========================================================
                        
                        const filteredBranchings = [];
                        const processedSet = new Set(processed);
                        
                        // build fast lookup for processed configs
                        function makeKey(b) {
                            return `${b.parentId}|${[...b.children].sort().join(",")}`;
                        }
                        
                        // step 1: build overlap graph between branchings
                        const overlapGraph = new Map(); // index -> Set(indices)
                        
                        for (let i = 0; i < rawBranchings.length; i++) {
                            overlapGraph.set(i, new Set());
                        }
                        
                        function overlaps(a, b) {
                            const setA = new Set([a.parentId, ...a.children]);
                            const setB = new Set([b.parentId, ...b.children]);
                            for (const x of setA) if (setB.has(x)) return true;
                            return false;
                        }
                        
                        // build edges
                        for (let i = 0; i < rawBranchings.length; i++) {
                            for (let j = i + 1; j < rawBranchings.length; j++) {
                                if (overlaps(rawBranchings[i], rawBranchings[j])) {
                                    overlapGraph.get(i).add(j);
                                    overlapGraph.get(j).add(i);
                                }
                            }
                        }
                        
                        // step 2: find connected components (DFS)
                        const visited = new Set();
                        
                        function dfs(start, component) {
                            const stack = [start];
                        
                            while (stack.length) {
                                const i = stack.pop();
                                if (visited.has(i)) continue;
                        
                                visited.add(i);
                                component.push(i);
                        
                                for (const nei of overlapGraph.get(i)) {
                                    if (!visited.has(nei)) stack.push(nei);
                                }
                            }
                        }
                        
                        // step 3: process components
                        for (let i = 0; i < rawBranchings.length; i++) {
                        
                            if (visited.has(i)) continue;
                        
                            const component = [];
                            dfs(i, component);
                        
                            // singleton → NO pruning, always keep
                            if (component.length === 1) {
                                const b = rawBranchings[component[0]];
                                const key = makeKey(b);
                        
                                if (!processedSet.has(key)) {
                                    filteredBranchings.push(b);
                                } else {
                                    console.log("SKIP (already processed singleton):", b);
                                }
                        
                                continue;
                            }
                        
                            // cluster → pick ONE representative
                            let chosen = null;
                        
                            for (const idx of component) {
                                const b = rawBranchings[idx];
                                const key = makeKey(b);
                        
                                if (processedSet.has(key)) continue;
                        
                                chosen = b;
                                break;
                            }
                        
                            if (chosen) {
                                filteredBranchings.push(chosen);
                            }
                        
                            console.log("CLUSTER PRUNED:", component.map(i => rawBranchings[i]));
                        }
                        
                        console.log("SELECTED BRANCHINGS:", filteredBranchings);
        // =========================================================
        // 3. FILTER ALREADY PROCESSED CONFIGURATIONS
        // =========================================================

        const toSimulate = [];

        for (const b of filteredBranchings) {

            const key = `${b.parentId}|${b.children.sort().join(",")}`;

            if (processed.has(key)) {
                console.log("SKIP (already processed):", key);
                continue;
            }

            processed.add(key);
            toSimulate.push(b);
        }

        // =========================================================
        // STOP CONDITION CHECK (before simulation)
        // =========================================================

        const hasNewWork = toSimulate.length > 0;

        if (!hasNewWork && !changed) {
            console.log("STOP: no new branchings AND no graph changes");
            break;
        }

        // =========================================================
        // 4. SIMULATION (CURRENTLY DISABLED)
        // ONLY THIS IS ALLOWED TO TOUCH `changed`
        // =========================================================

        /*
        for (const b of toSimulate) {//start of simulating loop

            const children = b.children;

            for (let i = 0; i < children.length; i++) {
                for (let j = i + 1; j < children.length; j++) {

                    const a = children[i];
                    const bNode = children[j];

                    // simulate overlap rule (placeholder)
                    // if (overlap(...)) continue;

                    console.log("WOULD MERGE:", {
                        keep: a,
                        delete: bNode
                    });

                    // example mutation (future real logic)
                    // nodesDS.remove(bNode);
                    // edgesDS.add(...);

                    changed = true;
                }
            }
        }//end of simulating loop
        */

        //start of non-simulating loop
        for (const branching of toSimulate) {

    const childIds = branching.children;

    if (!childIds || childIds.length < 2) continue;

    // =====================================================
    // 1. BUILD FULL SPECIES SETS
    // =====================================================

    const speciesSets = new Map();

    for (const id of childIds) {
        speciesSets.set(id, getSpeciesSet(id));
    }

    // =====================================================
    // 2. GLOBAL DISJOINT CHECK (NO PAIRS ALLOWED TO OVERLAP)
    // =====================================================

    let validCluster = true;

    for (let i = 0; i < childIds.length; i++) {
        for (let j = i + 1; j < childIds.length; j++) {

            const a = speciesSets.get(childIds[i]);
            const b = speciesSets.get(childIds[j]);

            if (overlap(a, b)) {
                console.log(
                    "SKIP CLUSTER (species overlap):",
                    childIds[i],
                    childIds[j]
                );
                validCluster = false;
                break;
            }
        }
        if (!validCluster) break;
    }

    if (!validCluster) {
        continue;
    }

    // =====================================================
    // 3. PICK SURVIVOR (NO PAIRS, NO ITERATIVE MERGE)
    // =====================================================

    const keepId = childIds[0];
    const toDelete = childIds.slice(1);

    console.log("CLUSTER MERGE:", {
        keep: keepId,
        delete: toDelete
    });

    const parentId = branching.parentId;

    // =====================================================
    // 4. MERGE ALL AT ONCE
    // =====================================================

    for (const deleteId of toDelete) {

        // move children
        for (const childId of (children.get(deleteId) || [])) {
            edgesDS.add({
                from: keepId,
                to: childId
            });
        }

        // remove edges + node
        const removeEdges = edges
            .filter(e =>
                e.from === deleteId ||
                e.to === deleteId
            )
            .map(e => e.id);

        edgesDS.remove(removeEdges);
        nodesDS.remove(deleteId);

        deletedNodes.push(
            `${branching.label} [${deleteId}]`
        );
    }

    // =====================================================
    // 5. REWIRE SIBLINGS ONCE
    // =====================================================

    for (const siblingId of (children.get(parentId) || [])) {

        if (childIds.includes(siblingId)) continue;

        const parentSiblingEdges = edges
            .filter(e =>
                e.from === parentId &&
                e.to === siblingId
            )
            .map(e => e.id);

        edgesDS.remove(parentSiblingEdges);

        edgesDS.add({
            from: keepId,
            to: siblingId
        });
    }

    return deletedNodes.length ? deletedNodes : null;
}
        // =========================================================
        // END LOOP
        // =========================================================
        if (!changed && toSimulate.length === 0) {
            console.log("FINAL STOP");
            break;
        }
    }//end of non-simulating loop
    return deletedNodes.length ? deletedNodes : null;
}


function processBranching(branching, graph, processed, deletedNodes) {

    const nodesDS = graph.nodes;
    const edgesDS = graph.edges;

    const nodes = nodesDS.get();
    const edges = edgesDS.get();

    const children = new Map();
    const nodeMap = new Map();

    for (const n of nodes) {
        nodeMap.set(n.id, n);
        children.set(n.id, []);
    }

    for (const e of edges) {
        if (!children.has(e.from)) children.set(e.from, []);
        children.get(e.from).push(e.to);
    }

    // =====================================================
    // SPECIES LOGIC (UNCHANGED)
    // =====================================================

    function isIntegerLabel(label) {
        return /^\d+$/.test(String(label).trim());
    }

    function isSpeciesNode(id) {

        const node = nodeMap.get(id);
        if (!node) return false;
        if (isIntegerLabel(node.label)) return false;

        const cids = children.get(id) || [];
        if (cids.length === 0) return false;

        if (cids.some(cid => {
            const c = nodeMap.get(cid);
            return c && isIntegerLabel(c.label);
        })) return true;

        if (cids.every(cid => (children.get(cid) || []).length === 0)) {
            return true;
        }

        return false;
    }

    const speciesCache = new Map();

    function getSpeciesSet(id) {

            if (speciesCache.has(id)) {
                return speciesCache.get(id);
            }
        
            const result = new Set();
        
            const node = nodeMap.get(id);
            if (!node) return result;
        
            // species identity = LABEL (not id)
            if (isSpeciesNode(id)) {
                const label = String(node.label || node.title || "").trim();
                if (label) {
                    result.add(label);
                }
            }
        
            for (const childId of (children.get(id) || [])) {
                const childSet = getSpeciesSet(childId);
                for (const s of childSet) {
                    result.add(s);
                }
            }
        
            speciesCache.set(id, result);
            return result;
        }

    function overlap(a, b) {
        for (const x of a) {
            if (b.has(x)) return true;
        }
        return false;
    }

    // =====================================================
    // BUILD FULL CLUSTER
    // =====================================================

    const cluster = branching.children;

    if (!cluster || cluster.length < 2) return null;

    const speciesSets = new Map();

    for (const id of cluster) {
        speciesSets.set(id, getSpeciesSet(id));
    }

    // =====================================================
    // GLOBAL DISJOINTNESS CHECK (IMPORTANT FIX)
    // =====================================================

    for (let i = 0; i < cluster.length; i++) {
        for (let j = i + 1; j < cluster.length; j++) {

            const a = speciesSets.get(cluster[i]);
            const b = speciesSets.get(cluster[j]);

            if (overlap(a, b)) {
                console.log(
                    "SKIP CLUSTER (species overlap):",
                    cluster[i],
                    cluster[j]
                );
                return null;
            }
        }
    }

    // =====================================================
    // PICK SURVIVOR
    // =====================================================

    const keepId = cluster[0];
    const toDelete = cluster.slice(1);

    const parentId = branching.parentId;

    console.log("CLUSTER MERGE:");
    console.log("KEEP:", keepId);
    console.log("DELETE:", toDelete);

    // =====================================================
    // MERGE ALL AT ONCE
    // =====================================================

    for (const deleteId of toDelete) {

        // move children
        for (const childId of (children.get(deleteId) || [])) {
            edgesDS.add({
                from: keepId,
                to: childId
            });
        }

        // remove edges
        const removeEdges = edges
            .filter(e =>
                e.from === deleteId ||
                e.to === deleteId
            )
            .map(e => e.id);

        edgesDS.remove(removeEdges);
        nodesDS.remove(deleteId);

        deletedNodes.push(
            `${branching.label} [${deleteId}]`
        );
    }

    // =====================================================
    // REWIRE SIBLINGS ONCE
    // =====================================================

    for (const siblingId of (children.get(parentId) || [])) {

        if (cluster.includes(siblingId)) continue;

        const parentSiblingEdges = edges
            .filter(e =>
                e.from === parentId &&
                e.to === siblingId
            )
            .map(e => e.id);

        edgesDS.remove(parentSiblingEdges);

        edgesDS.add({
            from: keepId,
            to: siblingId
        });
    }

    return deletedNodes.length ? deletedNodes : null;
}
function mergeSameLabelChildrenIfDisjointSpecies2(graph, processed) {

    const nodesDS = graph.nodes;
    const edgesDS = graph.edges;

    const deletedNodes = [];

    window.__pass1_selected_branchings ??= [];

    while (true) {

        // =====================================================
        // CONTINUE EXISTING QUEUE
        // =====================================================

        if (window.__pass1_selected_branchings.length > 0) {

            console.log(
                "CONTINUING EXISTING QUEUE:",
                window.__pass1_selected_branchings
            );

            const branching =
                window.__pass1_selected_branchings.shift();

            return processBranching(
                branching,
                graph,
                processed,
                deletedNodes
            );
        }

        // =====================================================
        // REBUILD GRAPH
        // =====================================================

        const nodes = nodesDS.get();
        const edges = edgesDS.get();

        const children = new Map();
        const nodeMap = new Map();

        for (const n of nodes) {
            nodeMap.set(n.id, n);
            children.set(n.id, []);
        }

        for (const e of edges) {
            if (!children.has(e.from)) {
                children.set(e.from, []);
            }
            children.get(e.from).push(e.to);
        }

        // =====================================================
        // SPECIES LOGIC
        // =====================================================

        function isIntegerLabel(label) {
            return /^\d+$/.test(String(label).trim());
        }

        function isSpeciesNode(id) {

            const node = nodeMap.get(id);
            if (!node) return false;

            if (isIntegerLabel(node.label)) return false;

            const cids = children.get(id) || [];

            if (cids.length === 0) return false;

            if (
                cids.some(cid => {
                    const c = nodeMap.get(cid);
                    return c && isIntegerLabel(c.label);
                })
            ) {
                return true;
            }

            if (
                cids.every(cid =>
                    (children.get(cid) || []).length === 0
                )
            ) {
                return true;
            }

            return false;
        }

        const speciesCache = new Map();

        function getSpeciesSet(id) {

            if (speciesCache.has(id)) {
                return speciesCache.get(id);
            }
        
            const result = new Set();
        
            const node = nodeMap.get(id);
            if (!node) return result;
        
            // species identity = LABEL (not id)
            if (isSpeciesNode(id)) {
                const label = String(node.label || node.title || "").trim();
                if (label) {
                    result.add(label);
                }
            }
        
            for (const childId of (children.get(id) || [])) {
                const childSet = getSpeciesSet(childId);
                for (const s of childSet) {
                    result.add(s);
                }
            }
            speciesCache.set(id, result);
            return result;
        }

        function overlap(a, b) {
            for (const x of a) {
                if (b.has(x)) return true;
            }
            return false;
        }

        // =====================================================
        // FIND BRANCHINGS
        // =====================================================

        const rawBranchings = [];

        for (const parent of nodes) {

            const cids = children.get(parent.id) || [];

            if (cids.length < 2) continue;

            const sameLabelChildren = cids
                .map(id => nodeMap.get(id))
                .filter(
                    c =>
                        c &&
                        c.label === parent.label
                );

            if (sameLabelChildren.length < 2) continue;

            rawBranchings.push({
                parentId: parent.id,
                label: parent.label,
                children:
                    sameLabelChildren.map(c => c.id)
            });
        }

        // =====================================================
        // YOUR CURRENT 2.5 PRUNING BLOCK
        // =====================================================



        // =========================================================
        // 2.5 OVERLAP PRUNING (KEEP SINGLETONS, PRUNE ONLY CLUSTERS)
        // =========================================================
                        
                        const filteredBranchings = [];
                        const processedSet = new Set(processed);
                        
                        // build fast lookup for processed configs
                        function makeKey(b) {
                            return `${b.parentId}|${[...b.children].sort().join(",")}`;
                        }
                        
                        // step 1: build overlap graph between branchings
                        const overlapGraph = new Map(); // index -> Set(indices)
                        
                        for (let i = 0; i < rawBranchings.length; i++) {
                            overlapGraph.set(i, new Set());
                        }
                        
                        function overlaps(a, b) {
                            const setA = new Set([a.parentId, ...a.children]);
                            const setB = new Set([b.parentId, ...b.children]);
                            for (const x of setA) if (setB.has(x)) return true;
                            return false;
                        }
                        
                        // build edges
                        for (let i = 0; i < rawBranchings.length; i++) {
                            for (let j = i + 1; j < rawBranchings.length; j++) {
                                if (overlaps(rawBranchings[i], rawBranchings[j])) {
                                    overlapGraph.get(i).add(j);
                                    overlapGraph.get(j).add(i);
                                }
                            }
                        }
                        
                        // step 2: find connected components (DFS)
                        const visited = new Set();
                        
                        function dfs(start, component) {
                            const stack = [start];
                        
                            while (stack.length) {
                                const i = stack.pop();
                                if (visited.has(i)) continue;
                        
                                visited.add(i);
                                component.push(i);
                        
                                for (const nei of overlapGraph.get(i)) {
                                    if (!visited.has(nei)) stack.push(nei);
                                }
                            }
                        }
                        
                        // step 3: process components
                        for (let i = 0; i < rawBranchings.length; i++) {
                        
                            if (visited.has(i)) continue;
                        
                            const component = [];
                            dfs(i, component);
                        
                            // singleton → NO pruning, always keep
                            if (component.length === 1) {
                                const b = rawBranchings[component[0]];
                                const key = makeKey(b);
                        
                                if (!processedSet.has(key)) {
                                    filteredBranchings.push(b);
                                } else {
                                    console.log("SKIP (already processed singleton):", b);
                                }
                        
                                continue;
                            }
                        
                            // cluster → pick ONE representative
                            let chosen = null;
                        
                            for (const idx of component) {
                                const b = rawBranchings[idx];
                                const key = makeKey(b);
                        
                                if (processedSet.has(key)) continue;
                        
                                chosen = b;
                                break;
                            }
                        
                            if (chosen) {
                                filteredBranchings.push(chosen);
                            }
                        
                            console.log("CLUSTER PRUNED:", component.map(i => rawBranchings[i]));
                        }
                        
                        console.log("SELECTED BRANCHINGS:", filteredBranchings);


        // =====================================================
        // REMOVE PROCESSED
        // =====================================================

        const freshBranchings = [];

        for (const b of filteredBranchings) {

            const key =
                `${b.parentId}|${[...b.children]
                    .sort()
                    .join(",")}`;

            if (processed.has(key)) {
                continue;
            }

            freshBranchings.push(b);
        }

        if (freshBranchings.length === 0) {

            console.log(
                "CAREFUL MODE: no remaining branchings"
            );

            return null;
        }

        // =====================================================
        // FREEZE QUEUE
        // =====================================================

        window.__pass1_selected_branchings =
            [...freshBranchings];

        console.log(
            "NEW FROZEN QUEUE:",
            window.__pass1_selected_branchings
        );

        let result = null;

while (window.__pass1_selected_branchings.length > 0) {

    const branching =
        window.__pass1_selected_branchings.shift();

    console.log("TRY BRANCHING:", branching);

    const r = processBranching(
        branching,
        graph,
        processed,
        deletedNodes
    );

    // SKIP case
    if (r === null) {
        console.log("SKIPPED BRANCHING:", branching);
        continue;
    }

    // SUCCESS case
    result = r;
    return result;
    //break;
}
// if everything was skipped
console.log("ALL BRANCHINGS SKIPPED");
return

    }
}

/*const { mergeSameLabelChildrenIfDisjointSpecies } =
    require("./merge_utils.js");*/
/*function mergeSameLabelChildrenIfDisjointSpecies*/
//I mean, of course not all children have to have such label, but there must be multiple of children with the label of parent
//so, do something to it. I need way to see branching points before I actually enter any cycles of merging. Because I at least will need to know which overlap to leave them in peace


//mergeSameLabelChildrenIfDisjointSpecies(network.body.data);
//network.redraw();

/*
🧠 Intuition (what this means structurally)

You are saying:

“If two nodes claim the same label but represent completely separate species coverage, they are redundant copies and should be unified.”

But:

“If they share any species, they represent entangled structure and must remain separate.”
*/
//alert("A loop of merging disjoint species branching points is done")






function collapseSameLabelGeneNodes() {
    const n = network.body.data.nodes;
    const e = network.body.data.edges;
    let deletedNodes = [];

    const same = (a, b) =>
        String(a || "").trim() === String(b || "").trim();

    // -------------------------
    // helpers
    // -------------------------
    const getLabel = id => {
        const node = n.get(id);
        return node ? String(node.label || "").trim() : null;
    };


    /*
    "start.json" should become become "result of collapsing the start.json"
    Based on the examples and corrections you gave, the key rule is:

Collapse only linear same-label chains.

A node may be merged into its parent if:

parent label == child label
child is the only same-labeled child of that parent

When merging:

all non-chain children of both nodes become children of the surviving node
branching points stay
if a node has two same-label children, that is a branch and chain collapse stops there*/





/*
Make it stop merging in case inside linear line one node has in subtree a species but its child has at least one species which is in subtree of its parent. It means that at least one species newly introduced twice. It means you do not merge, but you treat the node like as if the node is a new branching point.

In my definition species is a node which has leaves. Or which has at least one child which has label consisting of integers. But speceis is never a node which has label consisting only of integers.

🔑 Correct model of your rule

We need to detect:

“Does this child subtree still contain species that already exist in sibling branches of the parent?”

If yes → this node is a duplication boundary, NOT a chain compression point.

🧠 Minimal correct formalization

For each parent → child in a same-label chain:

You collapse ONLY IF:

the child subtree does NOT contain any “species signal” that also appears elsewhere at the same parent level.

wait. Let me explain again
lets says their is linear Perciformes line of same label (Perciformes).
They migh have other children as subtree but they follow each other as a chain.
They goes like Perciformes(1)>Perciformes(2)>Perciformes(3)>Perciformes(4) (Leading to 2 siblings having label "Perciformes" and therefore being a branching point)
If suddenly all children subtrees of Perciformes(2) (but excluding Perciformes(3) and its children) have at least one species which exists in the whole subtree of Perciformes(3)(including even Perciformes(4)), then it means that you will collapse not
four nodes into one, but you will collapse  Perciformes(1) and Perciformes(2) into one node and  Perciformes(3) and Perciformes(4) into one node. Because  Perciformes(3) in branching node as it introduces species which was ever in any descendants of Perciformes(2)(excluding the branch Perciformes(3) of course)
Ah, now I see. The important thing is that the decision is made at the boundary between two consecutive same-label nodes, not on the whole chain and not on the child subtree alone.
For a boundary
Perciformes(2)
|
Perciformes(3)
define:
Left side
Everything under Perciformes(2) except the branch going through Perciformes(3).
Perciformes(2)
├─ branch A
├─ branch B
└─ Perciformes(3)   <- exclude this entire branch
Call the species found there:
leftSpecies
Right side
Everything under Perciformes(3):
Perciformes(3)
├─ ...
├─ ...
└─ Perciformes(4)
    └─ ...
including all descendants and later same-label nodes.
Call this:
rightSpecies
Then compute:
intersection(leftSpecies, rightSpecies)
If non-empty:
intersection.size > 0
then Perciformes(3) is biologically meaningful because it introduces a lineage containing species already present elsewhere under Perciformes(2).
So the boundary
Perciformes(2)
|
Perciformes(3)
must be preserved.
In your example:
P1
|
P2
|
P3
|
P4
suppose:
P2
├─ species A
└─ P3
    ├─ species A
    └─ ...
Then at boundary P2 -> P3:
leftSpecies  = {A}
rightSpecies = {A,...}
overlap exists.
Therefore:
P1--P2    KEEP BOUNDARY    P3--P4
and compression becomes
collapse(P1,P2)
collapse(P3,P4)
instead of
collapse(P1,P2,P3,P4)

So if newick spread one taxon into many nodes leading to taxa groups but it puts some species into more than 1 group, then I count it as duplication. This is how I avoid a problem of calling some branched capital letter and other branches ("mystery"+the rest of capital letters) because of not knowing whether the branching is orthologous or paralogous

I meant that the breaking point should be not the parent whose child has at least one species in common with a parent axcluding child. But that child must be a breaking point. So having Perciformes>Perciformes(child) and five(species) where Perciformes(child) every has any species "five" in ints descendants means that the breaking point is exactly Perciformes(child), not its parent. Please fix
*/
// -------------------------
// COLLAPSE SAME-LABEL CHAINS
// -------------------------
// -------------------------
// MAIN LOOP (SELF-CONTAINED)
// -------------------------
// -------------------------
// HELPERS
// -------------------------
// -------------------------
// MAIN LOOP (SELF-CONTAINED)
// -------------------------
let changed = true;
let changedAtLeastOnce = false;

while (changed) {
    changed = false;

    const E = e.get();

    const childrenMap = {};
    for (const ed of E) {
        if (!childrenMap[ed.from]) childrenMap[ed.from] = [];
        childrenMap[ed.from].push(ed.to);
    }

    const getLabel = id => {
        const node = n.get(id);
        return node && node.label ? node.label : "";
    };

    const isNumeric = l => /^\d+$/.test(String(l).trim());

    function isSpecies(id) {
        const label = getLabel(id);
        if (isNumeric(label)) return false;

        const ch = childrenMap[id] || [];
        for (const c of ch) {
            const gc = childrenMap[c] || [];
            if (gc.length === 0) return true;
            if (isNumeric(getLabel(c))) return true;
        }
        return false;
    }

    function collect(id, out = new Set()) {
        if (isSpecies(id)) out.add(getLabel(id));
        for (const c of (childrenMap[id] || [])) collect(c, out);
        return out;
    }

    function collectExcluding(id, skip, out = new Set()) {
        if (isSpecies(id)) out.add(getLabel(id));
        for (const c of (childrenMap[id] || [])) {
            if (c === skip) continue;
            collect(c, out);
        }
        return out;
    }

    function isBreakPoint(parentId, childId) {
        const left = collectExcluding(parentId, childId);
        const right = collect(childId);

        for (const s of left) {
            if (right.has(s)) return true;
        }
        return false;
    }

    outer:
    for (const parentId of Object.keys(childrenMap)) {

        const parentLabel = getLabel(parentId);
        if (!parentLabel) continue;

        const children = childrenMap[parentId] || [];

        const sameLabelChildren = children.filter(c =>
            getLabel(c) === parentLabel
        );

        if (sameLabelChildren.length !== 1) continue;

        const childId = sameLabelChildren[0];

        if (!n.get(childId)) continue;

        // IMPORTANT RULE: child is breakpoint => stop collapsing here
        if (isBreakPoint(parentId, childId)) continue;

        const grandChildren = childrenMap[childId] || [];

        for (const gc of grandChildren) {
            const exists = e.get({
                filter: x => x.from === parentId && x.to === gc
            });

            if (!exists.length) {
                e.add({ from: parentId, to: gc });
            }
        }

        const removeIds = e.get({
            filter: x =>
                (x.from === parentId && x.to === childId) ||
                x.from === childId
        }).map(x => x.id);

        e.remove(removeIds);

        const a = n.get(parentId);
        const b = n.get(childId);

        if (a && b) {
            n.update({
                id: parentId,
                x: (a.x + b.x) / 2,
                y: (a.y + b.y) / 2
            });
        }
        const node = n.get(childId);
        deletedNodes.push((node?.label || "(no label)") + " [" + childId + "]");
        n.remove(childId);

        changed = true;
        changedAtLeastOnce = true;
        break outer;
    }
}
return deletedNodes.length ? deletedNodes : null;
}//end of function collapseSameLabelGeneNodes()






//alert("collapsed same-label chains with breaking points and always ending with same label children of one same label parent")

    // -------------------------
// EXTRA PASS: MERGE SIBLINGS WITH SAME LABEL UNDER SAME PARENT
// -------------------------
// -------------------------
// EXTRA PASS (ITERATIVE): MERGE SIBLINGS WITH SAME LABEL
//🚫 do NOT merge siblings if their label equals their parent’s label (i.e. they are still part of a chain-collapse context)
// -------------------------


function mergeSameLabelSiblings() {

    let deletedNodes = [];

    const n = network.body.data.nodes;
    const e = network.body.data.edges;

    let changedAtLeastOnce = false;
    let changed = true;

    const getLabel = id => {
        const node = n.get(id);
        return node && node.label ? String(node.label).trim() : "";
    };

    while (changed) {
        changed = false;

        const E = e.get();
        const N = n.get();

        const childrenMap = {};
        for (const x of E) {
            if (!childrenMap[x.from]) childrenMap[x.from] = [];
            childrenMap[x.from].push(x.to);
        }

        for (const parentId of Object.keys(childrenMap)) {

            const children = childrenMap[parentId];
            if (!children || children.length < 2) continue;

            const labelGroups = {};

            const parentLbl = getLabel(parentId);

            for (const c of children) {

                const lbl = getLabel(c);
                if (!lbl) continue;

                // optional rule: skip same-label chain nodes
                if (lbl === parentLbl) continue;

                if (!labelGroups[lbl]) labelGroups[lbl] = [];
                labelGroups[lbl].push(c);
            }

            for (const lbl in labelGroups) {

                const group = labelGroups[lbl];

                if (group.length < 2) continue;

                const keep = group[0];
                if (!n.get(keep)) continue;

                for (let i = 1; i < group.length; i++) {

                    const dup = group[i];
                    if (!n.get(dup)) continue;

                    const gc = childrenMap[dup] || [];

                    for (const g of gc) {
                        e.add({ from: keep, to: g });
                    }

                    const edgesToRemove = e.get({
                        filter: x => x.from === dup || x.to === dup
                    }).map(x => x.id);

                    e.remove(edgesToRemove);
                    const node = n.get(dup);
                    deletedNodes.push((node?.label || "(no label)") + " [" + dup + "]");
                    n.remove(dup);

                    changed = true;
                    changedAtLeastOnce = true;
                }
            }
        }
    }

    return deletedNodes.length ? deletedNodes : null;
}
/*
Now that works. Now please create third pass, it should look at all cases when labeled node has children at least some of which have same label as parent. and Merge them only if there is no single species common between them (because that would mean, they are orthologous branches, not paralogous)
*/



/*
I am testing, yes. My requirement is
Perciformes
 ├─ Perciformes → Perciformes → Perciformes
 └─ Perciformes → Perciformes → Perciformes → Perciformes
should become
Perciformes
 ├─ Perciformes
 └─ Perciformes

Perciformes
  |
Perciformes
 ├─ Perciformes → Perciformes → Perciformes
 └─ Perciformes → Perciformes → Perciformes → Perciformes
should become
Perciformes
 ├─ Perciformes
 └─ Perciformes

Perciformes
  |
Perciformes
 ├─ Perciformes → Perciformes → Perciformes
 └─ Perciformes → Perciformes → Perciformes → Perciformes
                                 ↓(third now)
                                Perciformes
                                 ↓
                                Perciformes
should become
Perciformes
 ├─ Perciformes
 └─ Perciformes → Perciformes → Perciformes
                    ↓(second now)
                  Perciformes
                                      */



    //if (asLineage) console.log("should collapse");
    //if (asLineage) collapseSameLabelGeneNodes();

    //if anything has any label which differs from the collapsed but several children have such label, then unite all such children nodes into one child node of that label. So it will become pass through node. Do so in every case when clildren of a labeled node have same label 



/*
🔵 MODE A — STRICT CAREFUL (oneSimplificationTypeAtATime = true)
run passes starting from cursor
stop at first success
cursor advances to next pass.
But for pass one cursor always stays at 1, till no change in PASS one is possible
❗ ONLY ONE SUCCESS PER CLICK
🔵 MODE A — STRICT (oneSimplificationTypeAtATime = true)
run passes starting from cursor
stop at first success
cursor advances to next pass
❗ ONLY ONE SUCCESS PER CLICK
🔴 MODE B — FREE (false)
run passes starting from cursor
keep going through all 3 in a cycle
stop ONLY when:
full cycle produces no changes
cursor still advances on success
but system does NOT stop early per click
*/

window.__strict_mode_does_nothing =  false;//to relayout only if no strict mode or in strictmode when it does no changes in graph
window.__any_change_done = false;
window.__One_Simplification_Type_At_A_Time_Made_Change = false;

// persistent cursor (IMPORTANT: survives button clicks)
// persistent cursor (IMPORTANT: survives button clicks)
function simplificationClick() {

    //window.__strict_mode_does_nothing = false;//maybe it is better

    window.__simplificationCursor = window.__simplificationCursor ?? 1;
    let cursor = window.__simplificationCursor;

    const tryPass = (passIndex, processedState = null) => {

        let deleted = null;

        if (passIndex === 1) {

        if (careful) {

            deleted =
                mergeSameLabelChildrenIfDisjointSpecies2(
                    network.body.data,
                    processedState
                );

        } else {

            deleted =
                mergeSameLabelChildrenIfDisjointSpecies(
                    network.body.data
                );
        }

        } else if (passIndex === 2) {
            deleted = collapseSameLabelGeneNodes();

        } else if (passIndex === 3) {

            // Less-aggressive modes deliberately skip
            // the broad same-label sibling merge.
            if (lessAggressive) {return false;}
            deleted = mergeSameLabelSiblings();
        }

        if (deleted && deleted.length > 0) {

            document.getElementById("deletedNodesBtn").textContent =
                "Deleted by merging: " + deleted.join(", ");

            network.redraw();
            const passTexts = [
    "PASS 1.A loop of merging disjoint species branching points is done",
    "PASS 2.collapsed same-label chains with breaking points and always ending with same label children of one same label parent",
    "PASS 3.MERGED SIBLINGS WITH SAME LABEL UNDER SAME PARENT OF A DIFFERING LABEL"
];

const msg = passTexts
    .map((txt, idx) => {
        const passNo = idx + 1;

        if (passNo === passIndex) {
            return txt.replace(
                `PASS ${passNo}.`,
                `PASS ${passNo}(NOW).`
            );
        }

        return txt;
    })
    .join("\\n");

alert(msg);
        }

        return deleted;
    };


    function clear_orphan_edges()
    {const nodesDS = network.body.data.nodes;
const edgesDS = network.body.data.edges;

// build valid node set
const nodeSet = new Set(nodesDS.get().map(n => n.id));

// get all edges
const edges = edgesDS.get();

// find orphan edges
const orphanEdges = edges.filter(e =>
    !nodeSet.has(e.from) || !nodeSet.has(e.to)
);

// remove them
edgesDS.remove(orphanEdges.map(e => e.id));

console.log("REMOVED ORPHAN EDGES:", orphanEdges);}

    //const careful=true;
    let anyChange = false;
    
    // =========================
    // 🔵 STRICT CAREFUL MODE
    // =========================
    if (oneSimplificationTypeAtATime && careful) {
    console.log("careful mode")
    const result =tryPass(1,window.__processed_branchings);
    if (result && result.length > 0) {
        window.__One_Simplification_Type_At_A_Time_Made_Change = true;
        // stay on PASS 1
        window.__simplificationCursor = 1;
        clear_orphan_edges();
        return;
    }
    // PASS 1 exhausted
    window.__simplificationCursor = 2;
    const pass2Result = tryPass(2);
    if (pass2Result && pass2Result.length > 0) {window.__One_Simplification_Type_At_A_Time_Made_Change = true;
    clear_orphan_edges();
    return;}
    window.__simplificationCursor = 3;
    const pass3Result = tryPass(3);
    if (pass3Result && pass3Result.length > 0) {
    window.__One_Simplification_Type_At_A_Time_Made_Change = true;
    clear_orphan_edges();
    return;
    }
    alert(
        "Simplification done (no more changes possible)"
    );
    window.__strict_mode_does_nothing=true;
    return;
}

    // =========================
    // 🔵 STRICT MODE
    // =========================
    // STRICT MODE (oneSimplificationTypeAtATime, non-careful)
    if (oneSimplificationTypeAtATime) {
    
        const numberOfPasses = lessAggressive ? 2 : 3;
    
        for (let i = 0; i < numberOfPasses; i++) {
    
            const passIndex =
                ((cursor - 1 + i) % numberOfPasses) + 1;
    
            const result = tryPass(passIndex);
    
            if (result && result.length > 0) {
    
                window.__simplificationCursor =
                    (passIndex % numberOfPasses) + 1;
    
                window.__One_Simplification_Type_At_A_Time_Made_Change = true;
    
                return;
            }
        }
    
        window.__simplificationCursor = 1;
    
        alert(
            "Simplification done (no more changes possible, click the button again)"
        );
    
        window.__strict_mode_does_nothing = true;
    
        clear_orphan_edges();
    
        return;
    }

    // =========================
    // 🔴 FREE MODE (no stop per click)
    // =========================
    // FREE MODE
    const numberOfPasses = lessAggressive ? 2 : 3;
    
    let noChangeBatchStreak = 0;
    let passCursor = window.__simplificationCursor || 1;
    
    while (noChangeBatchStreak < numberOfPasses) {
    
        let anyChangeInBatch = false;
    
        // one batch = all active passes
        for (let i = 0; i < numberOfPasses; i++) {
    
            const passIndex =
                ((passCursor - 1 + i) % numberOfPasses) + 1;
            const result = tryPass(passIndex);
    
            if (result && result.length > 0) {
                anyChangeInBatch = true;
                anyChange = true;
                window.__simplificationCursor = (passIndex % numberOfPasses) + 1;
            }
        }
    
        // evaluate batch result
        if (anyChangeInBatch) {
            noChangeBatchStreak = 0;   // reset streak
        } else {
            noChangeBatchStreak++;     // count stable batch
        }
    
        // advance cursor after each batch
        passCursor = window.__simplificationCursor || passCursor;
    }

    // if nothing changed in full cycle
    if (!anyChange) {
        window.__simplificationCursor = 1;clear_orphan_edges();
        alert("Simplification done (no more changes possible)");
        
    }
    else
    {alert("Simplification of newick towards lineage format is done (full cycle mode)");
    clear_orphan_edges();
    window.__any_change_done=true;return}
}
let someresult=simplificationClick();
if ((!oneSimplificationTypeAtATime)&&(window.__any_change_done)) return;//that means that free mode made all changes and function interrupted itself, for you to click second time
if ((window.__One_Simplification_Type_At_A_Time_Made_Change)&&(oneSimplificationTypeAtATime)) return;

//window.__One_Simplification_Type_At_A_Time_Made_Change = true;//created if does not exist. would need to be recreated as false each time I delte or add node!
/*
Strict mode (oneSimplificationTypeAtATime=true)
simplification succeeds
returns immediately
window.__strict_mode_does_nothing=false
relayout skipped
simplification finds nothing
alert("Simplification done...")
window.__strict_mode_does_nothing=true
relayout executed
Free mode (oneSimplificationTypeAtATime=false)
relayout always executes after simplification
*/


//start of relayouting


function getGeneTreeSignature(nodesDS, edgesDS) {
    const nodes = nodesDS.get();const edges = edgesDS.get();
    function isListExpression(t) {
        if (!t) return false;t = String(t).trim();
        return ((t.startsWith("[") && t.endsWith("]")) ||(t.startsWith("(") && t.endsWith(")")) ||t.includes(",") ||t.includes(";"));
    }
    let geneSeed = null;
    for (const n of nodes) {if (isListExpression(n.title || n.label)) {
            geneSeed = n.id;
            break;}}
    if (!geneSeed) return null;
    const adj = {};const isMarker = (id) => String(id).startsWith("marker_");
    for (const e of edges) {
        if (isMarker(e.from) || isMarker(e.to)) continue;
        if (!adj[e.from]) adj[e.from] = [];
        if (!adj[e.to]) adj[e.to] = [];
        adj[e.from].push(e.to);adj[e.to].push(e.from);}
    const stack = [geneSeed];const seen = new Set();const geneNodes = [];const geneEdges = [];
    while (stack.length) {
        const id = stack.pop();
        if (seen.has(id)) continue;
        seen.add(id);geneNodes.push(id);
        for (const n of (adj[id] || [])) {stack.push(n);geneEdges.push([id, n].sort().join("->"));}}
    geneNodes.sort();geneEdges.sort();return JSON.stringify({nodes: geneNodes,edges: geneEdges});
    }//end of function getGeneTreeSignature

function runRelayoutIfNeeded() {
    setTimeout(() => {
        const nodesDS = network.body.data.nodes;
        const edgesDS = network.body.data.edges;
        const sig = getGeneTreeSignature(nodesDS, edgesDS);
        if (!sig) return;
        if (window.__lastGeneTreeSignature === sig) {
            console.log("SKIP RELAYOUT (gene tree unchanged) click button again");
            alert("SKIP RELAYOUT (gene tree unchanged) click button again")
            return;
        }
        window.__lastGeneTreeSignature = sig;
        runRelayout();
    }, 0);
}



//if ((window.__strict_mode_does_nothing && window.__One_Simplification_Type_At_A_Time_Made_Change) || ((!oneSimplificationTypeAtATime) && window.__any_change_done))
function runRelayout()
{if (window.__strict_mode_does_nothing || !oneSimplificationTypeAtATime)
{
const n = network.body.data.nodes;
const e = network.body.data.edges;
const markerOffsets = new Map();

for (const edge of e.get()) {
    if (!String(edge.to).startsWith("marker_")) continue;

    const parent = n.get(edge.from);
    const marker = n.get(edge.to);

    if (!parent || !marker) continue;

    markerOffsets.set(edge.to, {
        parent: edge.from,
        dx: (marker.x || 0) - (parent.x || 0),
        dy: (marker.y || 0) - (parent.y || 0)
    });
}
    // -------------------------
    // REBUILD TREE STRUCTURE
    // -------------------------
    const E2 = e.get();

    const adj2 = {};
    for (const x of E2) {
    
        if (String(x.from).startsWith("marker_")) continue;
        if (String(x.to).startsWith("marker_")) continue;
    
        if (!adj2[x.from]) adj2[x.from] = [];
        adj2[x.from].push(x.to);
    }

    // root detection (same as yours but safer)
    const all = new Set(n.get().map(x => x.id));
    for (const x of E2) all.delete(x.to);

    console.log("ROOT CANDIDATES", [...all]);
    const root = [...all][0] || n.get()[0]?.id;
    //const root = geneSeed;
    if (!root) return;

    // -------------------------
    // SUBTREE SIZE
    // -------------------------
    const sz = {};
    function S(x) {
        const c = adj2[x] || [];
        return sz[x] = c.length
            ? c.reduce((a, y) => a + S(y), 0)
            : 1;
    }
    S(root);

    // -------------------------
    // YOUR ORIGINAL BEAUTIFUL LAYOUT
    // -------------------------
    const pos = {};
    const X = 238 * (window.__stretchXFactor || 1.15);
    const Y = 80;

    const visited = new Set();

function P(x, d, y) {

    if (visited.has(x)) {
        console.log("VISITED TWICE", x);
        return;
    }

    visited.add(x);

    const c = adj2[x] || [];

    /*console.log(
        "LAYOUT NODE",
        x,
        "children:",
        c
    );*/

    const h = sz[x] * Y;

    pos[x] = {
        x: d * X,
        y: y + h / 2
    };

    let t = y;

    for (const k of c) {

        if (!n.get(k)) {
            /*console.log(
                "CHILD DOES NOT EXIST",
                x,
                "->",
                k
            );*/
        }

        P(k, d + 1, t);

        t += sz[k] * Y;
    }
}

    P(root, 0, 0);

    /*console.log(
    "NODE IN POS?",
    "auto_gene_1068_pass_1068_1069_1",
    pos["auto_gene_1068_pass_1068_1069_1"]
);*/

    // apply positions
    for (const id in pos) {
        n.update({
            id,
            x: pos[id].x,
            y: pos[id].y
        });
    }
    for (const [markerId, info] of markerOffsets) {
    
        const parentPos = pos[info.parent];
        if (!parentPos) continue;
    
        n.update({
            id: markerId,
            x: parentPos.x + info.dx,
            y: parentPos.y + info.dy
        });
    }

    // -------------------------
    // CAMERA FIT (unchanged, good)
    // -------------------------
    const ids = Object.keys(pos);
    network.fit({ nodes: ids, animation: false });

    let minX = 1e9, maxX = -1e9, minY = 1e9, maxY = -1e9;

    for (const id of ids) {
        const p = pos[id];
        minX = Math.min(minX, p.x);
        maxX = Math.max(maxX, p.x);
        minY = Math.min(minY, p.y);
        maxY = Math.max(maxY, p.y);
    }

    const cx = (minX + maxX) / 2;
    const cy = (minY + maxY) / 2;

    network.moveTo({
        position: { x: cx, y: cy },
        scale: 1.05,
        animation: false
    });

    network.redraw();}}//,end of function runRelayout
if (!forbidRelayout) {
    runRelayoutIfNeeded();
} else {
    console.log("RELAYOUT FORBIDDEN BY MODE");
};//end of relayouting

}//end of if(asLineage)//end of 3 loops of collapsing newick tree into lineage-styled gene tree



//now 3 passes of collapsing the tree were done


    //start of pass one
    //please, do it with a different rule if asLineage
/*    To solve, I will do : PASS 1 blindly gives non-orig markers in case some taxon happened more than once under some common ancestor taxon. My solution is that I allow that if only 2 of several same labeled nodes are truly paralogous(I mean they have at least one species in common), and other not with those, neither together, then the rest will get not just capital letter as a marker, but they will get "mystery"+that capital letter.(so it will be very clear that paralellity in newick tree was not because of paralogy, but was parallel to paralogy. So I do not make a conclusion whether that subtree is paralogous or orthologous)*/
    
    const nodesDS = network.body.data.nodes;
    const edgesDS = network.body.data.edges;
    const nodes = nodesDS.get();
    const edges = edgesDS.get();
    // ----------------------------
    // helpers
    // ----------------------------
    function isListExpression(title) {
        if (!title) return false;
        const t = String(title).trim();
        return (
            (t.startsWith("[") && t.endsWith("]")) ||
            (t.startsWith("(") && t.endsWith(")")) ||
            t.includes(",") ||
            t.includes(";")
        );
    }
    function isIntegerNode(n) {
        const l = String(n.label || "").trim();
        const t = String(n.title || "").trim();
        return /^\d+$/.test(l) && /^\d+$/.test(t);
    }
    function getLabel(n) {
        return String(n.label || n.title || "").trim();
    }
    function isValid(n) {
        return n && !isIntegerNode(n);
    }
    // ----------------------------
    // adjacency (MUST BE FIRST)
    // ----------------------------
    const adj = Object.create(null);
    const childrenMapLocal = Object.create(null);
    for (const e of edges) {
        if (!adj[e.from]) adj[e.from] = [];
        if (!adj[e.to]) adj[e.to] = [];
        adj[e.from].push(e.to);
        adj[e.to].push(e.from);
        if (!childrenMapLocal[e.from]) childrenMapLocal[e.from] = [];
        childrenMapLocal[e.from].push(e.to);
    }
    // ----------------------------
    // IMPORTANT: define BEFORE usage
    // ----------------------------
    const isLeaf = (id) =>
        !(childrenMapLocal[id] && childrenMapLocal[id].length);
    // ----------------------------
    // gene tree detection
    // ----------------------------
    let geneSeed = null;
    for (const n of nodes) {
        if (isLeaf(n.id)) continue;
        if (isIntegerNode(n)) continue;
        if (isListExpression(n.title || n.label)) {
            geneSeed = n.id;
            break;
        }
    }
    if (!geneSeed) {
        alert("No gene tree detected");
        return;
    }
    // ----------------------------
    // collect gene component
    // ----------------------------
    const visited = new Set();
    const stack = [geneSeed];
    const geneIds = [];
    while (stack.length) {
        const id = stack.pop();
        if (visited.has(id)) continue;
        visited.add(id);
        geneIds.push(id);
        for (const n of (adj[id] || [])) {
            stack.push(n);
        }
    }
    // ----------------------------
    // incoming edges
    // ----------------------------
    const incoming = {};
    for (const e of edges) {
        if (!incoming[e.to]) incoming[e.to] = [];
        incoming[e.to].push(e.from);
    }
    function getLabelSafe(id) {
        const n = nodesDS.get(id);
        return n ? getLabel(n) : "";
    }
    function isRootSameLabel(id, label) {
        const stack = (incoming[id] || []).slice();
        const seen = new Set();
        while (stack.length) {
            const p = stack.pop();
            if (seen.has(p)) continue;
            seen.add(p);
            const pn = nodesDS.get(p);
            if (!pn) continue;
            if (getLabel(pn) === label) return false;
            for (const pp of (incoming[p] || [])) {
                stack.push(pp);
            }
        }
        return true;
    }
    // ----------------------------
    // state machine
    // ----------------------------
    const state = new Map();
    function letter(i) {
        return String.fromCharCode(65 + i);
    }
    //for pass3
    function getParent(id) {
    const p = incoming[id];
    if (!p || p.length === 0) {
        return null;
    }
    return p[0];
}
function countLeaves(rootId) {
    let count = 0;
    const stack = [rootId];
    while (stack.length) {
        const id = stack.pop();
        const children =
            childrenMapLocal[id] || [];
        if (children.length === 0) {
            count++;
            continue;
        }
        children.forEach(c => stack.push(c));
    }
    return count;
}
    //it was for pass3
    const markerIds = [];
    function createMarker(nodeId, text, x, y) {
        const id = "marker_" + nodeId + "_" + Math.random();
        nodesDS.add({
            id,
            label: text,
            x: x + 15,
            y: y + 15,
            shape: "box",
            size: 12,
            color: {
                background: "lightgreen",
                border: "green"
            },
            font: { size: 10, color: "black" }
        });
        edgesDS.add({
            from: nodeId,
            to: id,
            color: "green"
        });
        markerIds.push(id);
    }
    // ----------------------------
    // PROCESS NODES
    // ----------------------------
    for (const id of geneIds) {
        if (isLeaf(id)) continue;
        const node = nodesDS.get(id);
        if (!node) continue;
        if (isIntegerNode(node)) continue;
        if (!isValid(node)) continue;
        const label = getLabel(node);
        const childIds = (childrenMapLocal[id] || [])
            .filter(c => {
                const cn = nodesDS.get(c);
                return cn && isValid(cn) && getLabel(cn) === label;
            });
        // ----------------------------
        // ROOT INIT
        // ----------------------------
        if (!state.has(id)) {
            const roots = [];
            for (const n of geneIds) {
                const nn = nodesDS.get(n);
                if (!nn) continue;
                if (!isValid(nn)) continue;
                if (getLabel(nn) !== label) continue;
                if (isRootSameLabel(n, label)) {
                    roots.push(n);
                }
            }
            if (roots.length === 1) {
                state.set(id, "orig");
            } else {
                const idx = roots.indexOf(id);
                state.set(id, letter(idx));
            }
        }
        //////
        const current = state.get(id);
const sameLabelChildren = childIds.filter(c => !isLeaf(c));

if (sameLabelChildren.length === 0) continue;

// ----------------------------
// LINEAGE MODE
// ----------------------------



if (asLineage) {


///////////////////////////////////////////////////////////////////////////////////////////////////////////////
        //nodesDS = network.body.data.nodes;
        //edgesDS = network.body.data.edges;
        // =====================================================
        // REBUILD GRAPH
        // =====================================================
        //nodes = nodesDS.get();
        //edges = edgesDS.get();
        children = new Map();
        nodeMap = new Map();
        
        for (const n of nodes) {nodeMap.set(n.id, n);children.set(n.id, []);}
        for (const e of edges) {if (!children.has(e.from)) {
                children.set(e.from, []);}
            children.get(e.from).push(e.to);}
        // =====================================================
        // SPECIES LOGIC
        // =====================================================
        function isIntegerLabel(label) {return /^\d+$/.test(String(label).trim());}
        function isSpeciesNode(id) {
            const node = nodeMap.get(id);
            if (!node) return false;
            if (isIntegerLabel(node.label)) return false;
            const cids = children.get(id) || [];
            if (cids.length === 0) return false;
            if (cids.some(cid => {const c = nodeMap.get(cid);return c && isIntegerLabel(c.label);})) {return true;}
            if (cids.every(cid =>(children.get(cid) || []).length === 0)) {return true;}
            return false;}
        const speciesCache = new Map();
        function getSpeciesSet(id) {
            if (speciesCache.has(id)) {return speciesCache.get(id);}
            const result = new Set();
            const node = nodeMap.get(id);
            if (!node) return result;
            if (isSpeciesNode(id)) {
                const label = String(node.label || node.title || "").trim();
                if (label) {result.add(label);}}
            for (const childId of (children.get(id) || [])) {
                const childSet = getSpeciesSet(childId);
                for (const s of childSet) {result.add(s);}}
            speciesCache.set(id, result);return result;}
        function overlap(a, b) {for (const x of a) {if (b.has(x)) return true;} 
        return false;}
///////////////////////////////////////////////////////////////////////////////////////////////////////////////





    if (sameLabelChildren.length === 1) {
    
    function getSpeciesOutsideChild(parentId, childId) {
    const result = new Set();
    for (const sib of (childrenMapLocal[parentId] || [])) {
        if (sib === childId) continue;
        for (const s of getSpeciesSet(sib)) {result.add(s);}}
    return result;}//end of function getSpeciesOutsideChild

        const c = sameLabelChildren[0];
        const parentNode = nodesDS.get(id);
        const childNode = nodesDS.get(c);
        const childSpecies = getSpeciesSet(c);
        const outsideSpecies = getSpeciesOutsideChild(id, c);
        
        const hasOverlap = overlap(childSpecies, outsideSpecies);

        if (!hasOverlap) {state.set(c, current + "orig");}
        else {state.set(c, current + letter(0));}

    } else {

        sameLabelChildren.forEach((c, i) => {
            state.set(c, current + letter(i));
        });
    }

} 

// ----------------------------
// NON-LINEAGE MODE (OLD BEHAVIOR)
// ----------------------------
else {

    if (sameLabelChildren.length === 1) {
        const c = sameLabelChildren[0];
        state.set(c, current + "orig");
    } else {
        sameLabelChildren.forEach((c, i) => {
            state.set(c, current + letter(i));
        });
    }
}
/////
    }
function registerLeafNodes() {
    const nodesDS = network.body.data.nodes;
    const edgesDS = network.body.data.edges;
    const nodes = nodesDS.get();
    const edges = edgesDS.get();
    // -----------------------------
    // detect list expression
    // -----------------------------
    function isListExpression(title) {
        if (!title) return false;
        const t = String(title).trim();
        return (
            (t.startsWith("[") && t.endsWith("]")) ||
            (t.startsWith("(") && t.endsWith(")")) ||
            t.includes(",") ||
            t.includes(";")
        );
    }
    // -----------------------------
    // build adjacency (UNDIRECTED)
    // -----------------------------
    const adj = {};
    for (const e of edges) {
        if (!adj[e.from]) adj[e.from] = [];
        if (!adj[e.to]) adj[e.to] = [];
        adj[e.from].push(e.to);
        adj[e.to].push(e.from);
    }
    // -----------------------------
    // find gene seed
    // -----------------------------
    let geneSeed = null;
    for (const n of nodes) {
        if (isListExpression(n.title || n.label)) {
            geneSeed = n.id;
            break;
        }
    }
    if (!geneSeed) {
        console.log("No gene tree detected");
        window.__leafNodes = new Set();
        return;
    }
    // -----------------------------
    // collect gene tree component
    // -----------------------------
    const visited = new Set();
    const stack = [geneSeed];
    const geneNodes = [];
    while (stack.length) {
        const id = stack.pop();
        if (visited.has(id)) continue;
        visited.add(id);
        geneNodes.push(id);
        for (const n of (adj[id] || [])) {
            stack.push(n);
        }
    }
    const geneSet = new Set(geneNodes);
    // compute leaves ONLY inside gene tree
    const childrenMap = {};
    for (const e of edges) {
        if (!childrenMap[e.from]) {
            childrenMap[e.from] = [];
        }
        childrenMap[e.from].push(e.to);
    }
    const leafSet = new Set();
    for (const id of geneNodes) {
        const children = childrenMap[id] || [];
        // only consider nodes inside gene tree
        const validChildren = children.filter(c => geneSet.has(c));
        if (validChildren.length === 0) {
            leafSet.add(id);
        }
    }
    window.__leafNodes = leafSet;
}



/*

gather all cases where in state there was substring "orig" but state is longer than such end

check if any addition of orig appears despite in simplified tree its parent's subtree(excluding the child, getting additional "orig") had at least one same as what child has.

Then also check for every species and every node of it whether each close common ancestor with it and further and further same labeled species node (start from the closest same labeled species node) has children of which at least one has marker ending with a capital letter.
gather all cases where in state there was substring "orig" but state is longer than such end

check if any addition of orig appears despite in simplified tree its parent's subtree(excluding the child, getting additional "orig") had at least one same as what child has.

Then also check for every species and every node of it whether each close common ancestor with it and further and further same labeled species node (start from the closest same labeled species node) has children of which at least one has marker ending with a capital letter.
*/




console.log("=== PASS 1 STATE ===");
for (const [id, marker] of state.entries()) {
    const node = nodesDS.get(id);
    console.log({
        id,
        label: node ? node.label : "(missing)",
        marker
    });
}
console.log("=== PASS 1 PROPAGATION ===");
for (const e of edges) {
    const parentMarker = state.get(e.from);
    const childMarker  = state.get(e.to);
    if (!parentMarker && !childMarker) {
        continue;
    }
    console.log({
        from: e.from,
        fromLabel: nodesDS.get(e.from)?.label,
        fromMarker: parentMarker,
        to: e.to,
        toLabel: nodesDS.get(e.to)?.label,
        toMarker: childMarker
    });
}

//text here. Are the letters assigned well? Then go to test pass 2



/*for each edge it outputs only
from: "gene_1268"
fromLabel: "Perciformes"
fromMarker: "orig"
to: "gene_1272"
toLabel: "Perciformes"
toMarker: "origorig"
*/


//pass 2

/*Finds the gene tree again.Detects the same geneSeed.Builds an undirected adjacency graph.Collects the connected component containing the gene tree.Builds a directed children map.Determines which nodes are leaves.A node is a leaf if it has no children inside the gene tree.It ignores nodes outside the connected gene component.Stores the result globally*/

registerLeafNodes();

console.log("=== LEAF NODES ===");

for (const id of window.__leafNodes) {
    const node = nodesDS.get(id);console.log({id,label: node?.label});}


    //pass 3 adds green markers to proteins. It steps up the tree. It gathers taxon labels and their green marker labels texts, in cases texts are not "orig". Then surrounds taxon name and marker label with brackets. Such is each line of a protein marker
    // ----------------------------
// PASS 3
// LEAF MARKERS
// ----------------------------

for (const leafId of geneIds) {
    if (!isLeaf(leafId)) {continue;}
    const leafNode = nodesDS.get(leafId);
    if (!leafNode) {continue;}
    let current =getParent(leafId);
    const pieces = [];
    let nearestSpeciesNode = null;
    while (current) {
    const node =nodesDS.get(current);
    if (node &&!isIntegerNode(node)) {
        if (nearestSpeciesNode === null) {nearestSpeciesNode = current;}
        const marker =state.get(current);
        if (marker && marker !== "orig") {
            pieces.push("\\n(" +getLabel(node) +" " +marker +")"
            );}}
    current =getParent(current);}
    if (pieces.length === 0 && nearestSpeciesNode === null) {continue;}
    let text =pieces.reverse().join("").replace(/^\\n+/, "");//join in the opposite order and trim leading newline
    // -----------------
    // species-specific
    // -----------------
    if (nearestSpeciesNode) {const speciesNode =nodesDS.get(nearestSpeciesNode);const leafCount =countLeaves(nearestSpeciesNode);
        if (leafCount > 1) {text +="\\nspecies specific paralogs, " +getLabel(speciesNode) +"";}}
    if (!text) {continue;}
    createMarker(leafId,text,leafNode.x + 30,leafNode.y + 45);
    }
    //end of pass 3
    console.log("pass 3 ended")

    
    /*
    please make a fourth pass
    it should notice that divided by \\n lines starting with ( and ending with ) at least some for a gene have end not "orig" but some of capital letters A,B,C etc.
    please in the fourth pass consider those lines in markers of leaves. Strip of brackets such lines. Divide by last " " whitespace, so you will make 2 words, last of which does not end with orig.
    Then in the whole gene tree look for nodes with the label being first word alternative ending : like all other possible A,B,C (maybe remember in advance).
    Then find the closest of them. And find common ancestor only with the closest of them(otherwise the ancestor would be too far). "    From " + Copy label of that ancestor then " ", + its marker's text  + ">" + the last letter of the original     bracketed line. The resulting string must be added as a postfix to the original bracketed line
    */

    // ----------------------------
    // render markers
    // ----------------------------
    for (const id of geneIds) {
        const node = nodesDS.get(id);
        if (!node) continue;
        const s = state.get(id);
        if (!s) continue;
        createMarker(id, s, node.x, node.y);
    }
    window.__speciesMarkers = markerIds;
    network.redraw();


    //if (asLineage) return;
    //pass 4
    
    function runPass4LeafMarkerEnhancement(options = {}) {
    const explanations =options.explanations !== false;
    const nodesDS = network.body.data.nodes;
    const edgesDS = network.body.data.edges;
    const markerIds =window.__speciesMarkers || [];
    if (!markerIds.length) return;
    // -----------------------------
    // edge label state (NEW)
    // -----------------------------
    if (!window.__lcaEdgeLabels) {window.__lcaEdgeLabels = {};}
    function edgeKey(a, b) {return a + "__" + b;}
    function getEdge(from, to) {return edgesDS.get().find(e =>e.from === from && e.to === to);
    }

    // -----------------------------
    // adjacency
    // -----------------------------
    const incoming = {};
    const childrenMap = {};
    for (const e of edgesDS.get()) {
        if (!incoming[e.to]) incoming[e.to] = [];
        incoming[e.to].push(e.from);
        if (!childrenMap[e.from]) childrenMap[e.from] = [];
        childrenMap[e.from].push(e.to);
    }
    function getParent(id) {return incoming[id]?.[0] || null;}
    function getChildren(id) {return childrenMap[id] || [];}
    
    function getMarkerOfNode(nodeId) {
        const children = getChildren(nodeId);
        for (const c of children) {
            if (!markerIds.includes(c)) continue;
            const m = nodesDS.get(c);
            if (!m) continue;
            return String(m.label || "").trim();
        }
        return null;
    }


    // -----------------------------
    // subtree check
    // -----------------------------
    function subtreeContains(rootId, targetId) {
        const stack = [rootId];
        const visited = new Set();
        while (stack.length) {
            const id = stack.pop();
            if (id === targetId) return true;
            if (visited.has(id)) continue;
            visited.add(id);
            for (const c of getChildren(id)) {
                if (markerIds.includes(c)) continue;
                stack.push(c);}}
        return false;}
    // -----------------------------
    // ancestor chain
    // -----------------------------
    function ancestorChain(id) {
        const result = [];
        let current = id;
        while (current) {
            result.push(current);
            current = getParent(current);
            if (markerIds.includes(current)) {current = getParent(current);}}
        return result;}

    function latestCommonAncestor(a, b) {
        const aAnc = ancestorChain(a);const bSet = new Set(ancestorChain(b));
        for (const x of aAnc) {if (bSet.has(x)) return x;}
        return null;}
   // ------------------------------------
    // orig lines to revisit later
    // ------------------------------------
    const deferredOrigLines = [];
    // -----------------------------
    console.log("PASS 4 SETUP COMPLETE");
    console.log("markerIds", markerIds);
    console.log("incoming", incoming);
    console.log("childrenMap", childrenMap);
    //next part of debug
    // process markers
    // -----------------------------
    for (const markerId of markerIds) {
        console.log("MARKER", markerId);
        const markerNode = nodesDS.get(markerId);
        console.log("LABEL",markerNode.label);
        if (!markerNode) continue;
        const originalLabel = String(markerNode.label || "");
        const lines = originalLabel.split("\\n");
        const sourceNode = getParent(markerId);
        if (!sourceNode) continue;
        const newLines = [];
        for (const line of lines) {
            let updatedLine = line;
            if (line.startsWith("(") && line.endsWith(")")) {
                const inside = line.slice(1, -1).trim();
                const lastSpace = inside.lastIndexOf(" ");
                if (lastSpace > 0) {
                    const candidateLabel = inside.slice(0, lastSpace);
                    const myMarker = inside.slice(lastSpace + 1);
                    if (!myMarker.endsWith("orig")) {
                        const m = myMarker.match(/^(.*?)([A-Z])$/);
                        if (m) {
                            const prefix = m[1];
                            const myLetter = m[2];
                            const candidates = [];
                            for (const n of nodesDS.get()) {
                                if (String(n.label || "").trim() !== candidateLabel) continue;
                                const markerText = getMarkerOfNode(n.id);
                                if (!markerText) continue;
                                const mm = markerText.match(/^(.*?)([A-Z])$/);
                                if (!mm) continue;
                                if (mm[1] !== prefix) continue;
                                if (mm[2] === myLetter) continue;
                                candidates.push({
                                    nodeId: n.id,
                                    marker: markerText});}
                            let best = null;
                            let bestSteps = Infinity;
                            let ancestor = sourceNode;
                            let steps = 0;
                            while (ancestor) {
                                for (const c of candidates) {
                                    if (subtreeContains(ancestor, c.nodeId)) {
                                        if (steps < bestSteps) {
                                            bestSteps = steps;
                                            best = c;
                                        }
                                    }
                                }
                                ancestor = getParent(ancestor);
                                steps++;
                            }
                            if (best) {
                                const lca = latestCommonAncestor(sourceNode, best.nodeId);
                                let ancestorLabel = "";
                                let ancestorMarker = "";
                                if (lca) {
                                    const lcaNode = nodesDS.get(lca);
                                    ancestorLabel =lcaNode ? String(lcaNode.label || "") : "";
                                    ancestorMarker =getMarkerOfNode(lca) || "";}
                                // -----------------------------
                                // NEW: find LCA → child edge on path
                                // -----------------------------
                                /*let edgeLetter = "";*/
                                if (lca) {
                                    let pathNode = sourceNode;
                                    let childOnPath = null;
                                    while (getParent(pathNode) !== lca) {
                                        pathNode = getParent(pathNode);
                                        if (!pathNode) break;}
                                    childOnPath = pathNode;
                                    if (childOnPath) {const key = edgeKey(lca, childOnPath);/*edgeLetter =window.__lcaEdgeLabels?.[key] || "";*/
    if (!window.__duplicationNodes) {window.__duplicationNodes = new Set();}window.__duplicationNodes.add(lca);/*window.__duplicationNodes.add(childOnPath);*/}//strange part about window.__duplicationNodes.add(childOnPath);?
                                }
                                const rejected = candidates.filter(c => c.nodeId !== best.nodeId).map(c => c.marker);
                                let rejectedText = "";
                                if (rejected.length > 0) {rejectedText =". Not chosen candidates: " +rejected.join(",");}
                                updatedLine +=" From common ancestor " +ancestorLabel +" marked as " +ancestorMarker +" of the closest candidate " +candidateLabel +" marked as " +best.marker +rejectedText +". Part of name: " +ancestorLabel +" " +(ancestorMarker === "orig" ? "" : ancestorMarker) ;/*+" dup"+edgeLetter*/;
                                window.__deferredDupNames.push({markerId,sourceNode,candidateLabel,myMarker,updatedLine,ancestorLabel,ancestorMarker});
                            }
                            else
                            {console.log("no best no best no best no best no best no best no best no best no best no best ");console.log("updatedLine");console.log(updatedLine);console.log("sourceNode");console.log(sourceNode);console.log("candidateLabel");console.log(candidateLabel);console.log("candidates");console.log(candidates);
                            
                            //if one step of it up leads to the same label, then as exclusion, you make common acestor, its marker, no closest candidate
                            }
                        }
                        else
                        {console.log("SKIPPED MARKER",myMarker);}
                    }
                    //alternative to if (!myMarker.endsWith("orig")) 
                    else {
// myMarker ends with "orig"
    
    console.log("the line is orig?the line is orig?the line is orig?the line is orig?the line is orig?the line is orig?the line is orig?the line is orig?the line is orig?")
    console.log(updatedLine)
    deferredOrigLines.push({markerId,sourceNode,candidateLabel,myMarker,updatedLine});
}
//end of alternative to if (!myMarker.endsWith("orig")) 
                }//end of if (lastSpace > 0) 
            }//end of if (line.startsWith("(") && line.endsWith(")")) 
            newLines.push(updatedLine);
        }//end of going through lines and making variable newLines
        //end of loop for (const line of lines) 
// DEBUG HERE
/*console.log("ORIGINAL LABEL");
console.log(JSON.stringify(originalLabel));*/
const sourceNodeLabel =
    nodesDS.get(sourceNode)
    ? String(nodesDS.get(sourceNode).label || "")
    : "<no source node>";
/*console.log("=================================");
console.log("MARKER ID:", markerId);
console.log("SOURCE NODE ID:", sourceNode);
console.log("SOURCE NODE LABEL:", sourceNodeLabel);
console.log("MARKER TEXT:");
console.log(originalLabel);
console.log("=================================");
console.log("NEWLINES");
console.log(JSON.stringify(newLines));*/
// remove leading empty lines
while (newLines.length > 0 && String(newLines[0]).trim() === "") {newLines.shift();}
    nodesDS.update({id: markerId,label: newLines.join("\\n")});
    }//the end of for (const markerId of markerIds) 
    //despite the loop end the function continues runPass4LeafMarkerEnhancement even if full or abrupted loops of (const markerId of markerIds)  went on. Next loop will be deferredOrigLines
    // =====================================
// revisit orig lines AFTER duplication
// nodes and edge labels already exist
// =====================================
/*
please change the whole code because I meant that the candidateLabel and myMarker are unique combination. The gene tree must be searched for it. And the parentId must take take from the parent of found node, not from the parent of the original node which had the sentence
*/
console.log("deferredOrigLines")
console.log(deferredOrigLines)
//gives names to edges
//network.redraw();return    //prematurely interrupt the function of unPass4LeafMarkerEnhancement. So loop  (const markerId of markerIds) is done and loop (const item of deferredOrigLines) will not go
for (const item of deferredOrigLines) {
    const {markerId,sourceNode,candidateLabel,myMarker,updatedLine} = item;
    console.log("line was nothing?line was nothing?line was nothing?line was nothing?line was nothing?line was nothing?line was nothing?")
    console.log(updatedLine)
    const markerNode =nodesDS.get(markerId);
    if (!markerNode) continue;
    // -----------------------------------
    // NEW:
    // find unique node by
    // (candidateLabel,myMarker)
    // -----------------------------------
    let foundNodeId = null;
    for (const n of nodesDS.get()) {
        const nodeLabel =String(n.label || "").trim();
        if (nodeLabel !== candidateLabel) continue;
        const markerText =String(getMarkerOfNode(n.id) || "").trim();
        if (markerText !== myMarker)continue;
        foundNodeId = n.id;
        break;}
    console.log("foundNodeId by label+marker:",foundNodeId);
    if (!foundNodeId) continue;
    const foundNode =nodesDS.get(foundNodeId);
    console.log("found node label:",foundNode ? foundNode.label : "(missing)");
    // -----------------------------------
    // IMPORTANT CHANGE
    // parent comes from found node
    // -----------------------------------
    let parentId =getParent(foundNodeId);
    console.log("parentId of found node:");
    console.log(parentId);
    if (!parentId) continue;
    const parentNodeObj = nodesDS.get(parentId);
    console.log("parent label:");
    console.log(parentNodeObj ? parentNodeObj.label : "(missing)");
    if (!window.__duplicationNodes || !window.__duplicationNodes.has(parentId)) {continue;}

// ----------------------------------
// existing label already present?
// ----------------------------------
// ----------------------------------
// if missing, derive from sibling markers
// ----------------------------------
/*
let dupLetter = "";

const edge = edgesDS.get().find(
    e => String(e.from) === String(parentId) &&
         String(e.to) === String(foundNodeId)
);

if (edge) dupLetter = String(edge.label || "").trim();

if (!dupLetter) continue;
*/

    const parentNode =nodesDS.get(parentId);
    if (!parentNode) continue;
    const parentMarker =getMarkerOfNode(parentId) || "";
    const addition =" Part of name: " +parentNode.label +" " +parentMarker; /*+" dup" +dupLetter*/;
            console.log("ADDING PART OF NAME",candidateLabel,addition);
    console.log("markerNode.label")
    console.log(markerNode.label)
    console.log("updatedLine")
    console.log(updatedLine)
    console.log("updatedLine + addition")
    console.log(updatedLine + addition)
    const line_plus_addition=updatedLine + addition
    const updated =String(markerNode.label || "").replace(updatedLine,updatedLine + addition);
    
    console.log("updatedupdatedupdatedupdatedupdatedupdatedupdatedupdatedupdatedupdatedupdatedupdatedupdatedupdatedupdatedupdatedupdatedupdatedupdatedupdatedupdated")
    console.log(updated)
    nodesDS.update({id: markerId,label: updated});
    //const ancestorNode = nodesDS.get(parentId);
    const ancestorLabelNow =parentNode.label
    //const ancestorMarker =parentMarker;
    console.log("is it exactly one line, or not?is it exactly one line, or not?is it exactly one line, or not?is it exactly one line, or not?is it exactly one line, or not?is it exactly one line, or not?is it exactly one line, or not?")
    console.log("markerId,line_plus_addition,parentId,foundNodeId,ancestorLabelNow,parentMarker")
    console.log(markerId,line_plus_addition,parentId,foundNodeId,ancestorLabelNow,parentMarker)
    window.__deferredOrigForDup.push({markerId,line_plus_addition,parentId,foundNodeId,ancestorLabelNow,parentMarker});
}//end of for (const item of deferredOrigLines)  loop
    // =====================================
// END OF revisit orig lines AFTER duplication
// nodes and edge labels already exist
// =====================================
    network.redraw();
    //end of function runPass4LeafMarkerEnhancement(
}

    window.__deferredOrigForDup = [];
    window.__deferredDupNames = [];
    runPass4LeafMarkerEnhancement({ explanations });//or just (options) //This function will add words to protein marker bracketed lines
    //stop everything before runPass4LeafMarkerEnhancement
    
    
    console.log("what did it defer?");
    console.log("window.__deferredOrigForDup");
    console.log(window.__deferredOrigForDup);//will be empty in mode of asLineage
    console.log("window.__deferredDupNames");
    console.log(window.__deferredDupNames);//very good output
    console.log("GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG! GOOD DEBUG!");
    
    //return;//I prematurely stop before labeling duplication edges and whatever is next
 function labelAllDuplicationEdges() {
 /*
 Decides which child corresponds to which letter label (A, B, sometimes C…)
Writes that letter into:
edgesDS.update({ label: letter })
a global mapping: window.__lcaEdgeLabels
It assumes these already exist:
 Global state
window.__duplicationNodes
set of nodes considered duplication points
window.__speciesMarkers
marker nodes used elsewhere (excluded from traversal)
geneIds
subset of nodes in gene tree context
*/

    function findNodeByLabelAndMarker(label, marker) {
        for (const n of nodesDS.get()) {
            if (String(n.label || "").trim() !== String(label).trim()) continue;
            const m = getMarkerOfNode(n.id);
            if (String(m || "").trim() === String(marker).trim()) return n.id;
        }
        return null;
    }
    function getMarkerOfNode(nodeId) {
        const children = getChildren(nodeId);
        for (const c of children) {
            if (!markerIds.includes(c)) continue;
            const m = nodesDS.get(c);
            if (!m) continue;
            return String(m.label || "").trim();
        }
        return null;
    }
    function subtreeContains(rootId, targetId) {
        const stack = [rootId], visited = new Set();
        while (stack.length) {
            const id = stack.pop();
            if (id === targetId) return true;
            if (visited.has(id)) continue;
            visited.add(id);
            for (const c of getChildren(id)) {
                if (!markerIds.includes(c)) stack.push(c);
            }
        }
        return false;
    }
    function ancestorChain(id) {
        const result = [];
        let current = id;
        while (current) {
            result.push(current);
            current = getParent(current);
            if (markerIds.includes(current)) current = getParent(current);
        }
        return result;
    }

    function latestCommonAncestor(a, b) {
        const aAnc = ancestorChain(a);
        const bSet = new Set(ancestorChain(b));
        for (const x of aAnc) if (bSet.has(x)) return x;
        return null;
    }

    const explanations = options.explanations !== false;
    const nodesDS = network.body.data.nodes;
    const edgesDS = network.body.data.edges;
    const markerIds = window.__speciesMarkers || [];

    if (!markerIds.length) return;

    if (!window.__lcaEdgeLabels)
        window.__lcaEdgeLabels = {};

    function edgeKey(a, b) {
        return a + "__" + b;
    }

    function getEdge(from, to) {
        return edgesDS.get().find(
            e => e.from === from && e.to === to
        );
    }

    const incoming = {};
    const childrenMap = {};

    for (const e of edgesDS.get()) {
        if (!incoming[e.to]) incoming[e.to] = [];
        incoming[e.to].push(e.from);

        if (!childrenMap[e.from]) childrenMap[e.from] = [];
        childrenMap[e.from].push(e.to);
    }

    function getParent(id) {
        return incoming[id]?.[0] || null;
    }

    function getChildren(id) {
        return childrenMap[id] || [];
    }

    function assignLabelsForDupNode(parentId) {

        function updateEdge(parentId, childId, letter) {

            const edge = edgesDS.get().find(
                e => e.from === parentId &&
                     e.to === childId
            );

            if (!edge) return;

            edgesDS.update({
                id: edge.id,

                label: letter,

                color: {
                    color: "darkgreen"
                },

                width: 25,
                length: 180,

                labelAlignment: "center",

                font: {
                    color: "red",
                    size: 60,
                    strokeWidth: 8,
                    strokeColor: "black"
                },

                arrows: {
                    to: {
                        enabled: false,
                        scaleFactor: 0
                    }
                }
            });
        }

        const children =
            getChildren(parentId)
            .filter(c => !markerIds.includes(c));

        if (children.length !== 2)
            return;

        const childA = children[0];
        const childB = children[1];

        const childAIsDup =
    geneIds.includes(childA);

const childBIsDup =
    geneIds.includes(childB);

    console.log("{parentId,parentLabel: nodesDS.get(parentId)?.label,childA,childALabel: nodesDS.get(childA)?.label,childAIsDup,childB,childBLabel: nodesDS.get(childB)?.label,childBIsDup}");

    console.log({
    parentId,
    parentLabel: nodesDS.get(parentId)?.label,
    childA,
    childALabel: nodesDS.get(childA)?.label,
    childAIsDup,
    childB,
    childBLabel: nodesDS.get(childB)?.label,
    childBIsDup
});

if (!childAIsDup && !childBIsDup)
    return;

        // NEW RULE:
        // skip terminal duplication nodes


        function markerLetter(m) {
            m = String(m || "").trim();
            return /[A-Z]$/.test(m)
                ? m.slice(-1)
                : null;
        }

        const markerA =
            markerLetter(getMarkerOfNode(childA));

        const markerB =
            markerLetter(getMarkerOfNode(childB));

        console.log("DUP NODE");
        console.log({
            parentId,
            parentLabel: nodesDS.get(parentId)?.label,
            childA,
            markerA,
            childB,
            markerB
        });

        let labelA;
        let labelB;
        if (markerA && markerB) {
            if (markerA !== markerB) {
                labelA = markerA;
                labelB = markerB;
            } else {
                if (markerA === "A") {
                    labelA = "A";
                    labelB = "B";
                } else {
                    labelA = markerA;
                    labelB = "A";
                }
            }
        } else if (markerA) {
            labelA = markerA;
            labelB = "A";
            if (labelA === "A")
                labelB = "B";
        } else if (markerB) {
            labelB = markerB;
            labelA = "A";
            if (labelB === "A")
                labelA = "B";
        } else {
            labelA = "A";
            labelB = "B";
        }
        console.log({
            markerA,
            markerB,
            labelA,
            labelB
        });
        window.__lcaEdgeLabels[
            edgeKey(parentId, childA)
        ] = labelA;
        window.__lcaEdgeLabels[
            edgeKey(parentId, childB)
        ] = labelB;
        updateEdge(parentId, childA, labelA);
        updateEdge(parentId, childB, labelB);
    }//end of function assignLabelsForDupNode



let proteinDistances =
typeof original_newick_for_distances !== "undefined" && original_newick_for_distances
? (() => {
    let t = original_newick_for_distances.replace(/\s+/g,'').split(/([(),:;])/).filter(Boolean),s = [], c = {children:[]}, o = c;
    for (let i=0;i<t.length;i++){
        let x=t[i];
        if(x=='('){let n={children:[],length:0};c.children.push(n);s.push(c);c=n;}
        else if(x==',') c=s[s.length-1];
        else if(x==')') c=s.pop();
        else if(x==':') c.length=parseFloat(t[++i]);
        else c.name=x;
    }

    let out={};

    (function f(n,l){
        let L=l+(n.length||0);
        if(!n.children.length){ if(n.name) out[n.name]=L; return; }
        for(let k of n.children) f(k,L);
    })(c,0);

    return out;
})()
: null;

//if (typeof original_newick_for_distances !== "undefined" && original_newick_for_distances)
function parseTree(newick) {
    let i = 0;

    function skipWhitespace() {
        while (/\s/.test(newick[i])) i++;
    }

    function parseNode() {
        skipWhitespace();

        const node = {
            name: "",
            len: 0,
            children: [],
            parent: null
        };

        // Internal node
        if (newick[i] === "(") {
            i++; // skip (

            while (true) {
                const child = parseNode();
                child.parent = node;
                node.children.push(child);

                skipWhitespace();

                if (newick[i] === ",") {
                    i++;
                    continue;
                }

                if (newick[i] === ")") {
                    i++;
                    break;
                }

                throw new Error("Unexpected character '" + newick[i] + "' at " + i);
            }
        }

        // Read node name
        skipWhitespace();
        let name = "";
        while (
            i < newick.length &&
            !["(", ")", ",", ":", ";"].includes(newick[i])
        ) {
            name += newick[i++];
        }
        node.name = name.trim();

        // Branch length
        if (newick[i] === ":") {
            i++;
            let len = "";
            while (
                i < newick.length &&
                !["(", ")", ",", ";"].includes(newick[i])
            ) {
                len += newick[i++];
            }
            node.len = parseFloat(len);
            if (Number.isNaN(node.len)) node.len = 0;
        }

        skipWhitespace();
        return node;
    }

    const root = parseNode();

    if (newick[i] === ";") i++;

    return root;
}

let tree = null;
if (typeof original_newick_for_distances !== "undefined" && original_newick_for_distances)
{
tree = parseTree(original_newick_for_distances);

const leafMap = new Map();


//const seen = new Set();

(function index(n) {
    if (n.children.length === 0 && n.name) {
        /*if (seen.has(n.name))
            console.log("DuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicateDuplicate:", n.name);*/

        //seen.add(n.name);
        leafMap.set(n.name, n);
    }
    for (const c of n.children) index(c);
})(tree);

function attachParents(node,parent=null){
    node.parent=parent;
    for(const c of node.children){
        attachParents(c,node);
    }
}
attachParents(tree);

let nextId = 0;
(function number(n){
    if(!n) return;
    n.debugId = nextId++;
    for(const c of n.children) number(c);
})(tree);


}




    
    //will need original newick tree, by the way, to find out what edges should share the same capital letter with the older paralog, becase on newick branch length
function assignLabelsForDupNode2(parentId) {
    const nodesDS = network.body.data.nodes;
    const edgesDS = network.body.data.edges;

    const edges = edgesDS.get();

    function updateEdge(parentId, childId) {
    const edge = edgesDS.get().find(e => e.from === parentId && e.to === childId);
    if (!edge) return;
    edgesDS.update({id: edge.id,color: {color: "darkgreen"},width: 25,length: 180,labelAlignment: "center",font: {color: "red",size: 40,strokeWidth: 8,strokeColor: "black"},arrows: {to: {enabled: false,scaleFactor: 0}}});}

    function isMarkerNode(id) {
        const n = nodesDS.get(id);
        if (!n) return true;
        const label = String(n.label || n.title || "");
        return (
            id.startsWith("marker_") ||
            label.startsWith("marker_") ||
            id.includes("marker")
        );
    }
    const children = edges
    .filter(e =>
        e.from === parentId &&
        !isMarkerNode(e.to)
    )
    .map(e => e.to);

    if (children.length < 2)
        return;


            // -------------------------
            // STEP 1.5: subtree taxon/species sets (DEBUG BLOCK)
            // -------------------------
            // -------------------------
            // STEP 1.5: subtree taxon/species sets (FIXED)
            // -------------------------
            function isProteinLeaf(n) {if (!n) return true;const label = String(n.label || n.title || "");return (isLeaf(n.id));}
            
            const nodes = nodesDS.get();
            const edgesAll = edgesDS.get();
            
            // children map
            const childrenMap = {};
            for (const e of edgesAll) {
                if (!childrenMap[e.from]) childrenMap[e.from] = [];
                childrenMap[e.from].push(e.to);
            }
            
            // reverse map (IMPORTANT for taxonomy propagation)
            const parentMap = {};
            for (const e of edgesAll) {
                if (!parentMap[e.to]) parentMap[e.to] = [];
                parentMap[e.to].push(e.from);
            }
            
            // leaf check
            function isLeaf(id) {
                return !childrenMap[id] || childrenMap[id].length === 0;
            }
            
            // integer node rule
            function isIntegerNode(n) {
                return /^\d+$/.test(String(n.label || "").trim());
            }
            
            // species rule (your definition)
            function isSpecies(node) {
                const id = node.id;
            
                const kids = (childrenMap[id] || []).filter(k => !isMarkerNode(k));
                if (kids.length === 0) return false;
            
                for (const k of kids) {
                    const kn = nodesDS.get(k);
                    if (!kn) continue;
            
                    const label = String(kn.label || kn.title || "").trim();
            
                    const isInteger = /^\d+$/.test(label);
            
                    // IMPORTANT: reuse global leaf definition logic
                    const isLeafNode =
                        (childrenMap[k] || []).filter(x => !isMarkerNode(x)).length === 0;
            
                    if (isLeafNode || isInteger) {
                        return true;
                    }
                }
            
                return false;
            }
            
            // collect ALL species nodes first
            const speciesSet = new Set();
            for (const n of nodes) {
                if (isSpecies(n)) {
                    speciesSet.add(n.id);//could be n.label
                }
            }

            //alert([...speciesSet]);//if label
            
            // propagate upward => taxa induction
            const taxonSet = new Set(speciesSet);
            const stack = [...speciesSet];
            
            while (stack.length) {
                const cur = stack.pop();
                const parents = parentMap[cur] || [];
            
                for (const p of parents) {
                    if (!taxonSet.has(p)) {
                        taxonSet.add(p);
                        stack.push(p);
                    }
                }
            }
            
            // subtree traversal (marker-safe)
            function getSubtree(id) {
                const stack = [id];
                const seen = new Set();
                const out = [];
            
                while (stack.length) {
                    const x = stack.pop();
                    if (seen.has(x)) continue;
                    seen.add(x);
                    out.push(x);
            
                    const kids = (childrenMap[x] || []).filter(k => !isMarkerNode(k));
                    for (const k of kids) stack.push(k);
                }
                return out;
            }
            
            // build subtree signature per child edge
            const subtreeTaxaMap = new Map();
            
            for (const cid of children) {
                const subtree = getSubtree(cid);
                const set = new Set();
            
                for (const nid of subtree) {
                    const n = nodesDS.get(nid);
                if (!n) continue;
                
                // 🚨 HARD FILTER: ignore proteins completely
                if (isProteinLeaf(n)) continue;
                
                // only allow real taxonomy nodes
                if (taxonSet.has(n.id)) {
                    set.add(String(n.label || n.title || "").trim());
                }
                }
            
                subtreeTaxaMap.set(cid, set);
            }
            
            console.log("SUBTREE TAXA MAP", subtreeTaxaMap);

            //end of STEP 1.5

            // -------------------------
            // STEP 1.75: determine "orig" edges
            // -------------------------
            
            const origChildren = new Set();
            
            for (const cid of children) {
            
                const mySet = subtreeTaxaMap.get(cid) || new Set();
            
                let sharesAnything = false;
            
                for (const other of children) {
                    if (other === cid) continue;
            
                    const otherSet = subtreeTaxaMap.get(other) || new Set();
            
                    for (const x of mySet) {
                        if (otherSet.has(x)) {
                            sharesAnything = true;
                            break;
                        }
                    }
            
                    if (sharesAnything) break;
                }
            
                // completely disjoint from every sibling subtree
                if (!sharesAnything) {
                    origChildren.add(cid);
                }
            }
            
            console.log("ORIG CHILDREN", origChildren);


            // -------------------------
            // STEP 1.8: protein groups per edge (ONLY if Newick exists)(ALL CHILDREN, NO EXCLUSION)(MARKER-SAFE, COMPLETE)
            // -------------------------
            
            const edgeProteinGroups = new Map();
            
            if (typeof original_newick_for_distances !== "undefined" && original_newick_for_distances) {
            
                for (const cid of children) {
            
                    const subtree = getSubtree(cid);
                    const proteins = new Set();
            
                    for (const nid of subtree) {
                        const n = nodesDS.get(nid);
                        if (!n) continue;
            
                        // ❗ ONLY ignore markers structurally, NOT proteins
                        if (isMarkerNode(nid)) continue;
            
                        const label = String(n.label || n.title || "").trim();
                        if (!label) continue;
            
                        // protein = leaf after marker removal only
                        const kids = (childrenMap[nid] || []).filter(k => !isMarkerNode(k));
                        const isLeafNode = kids.length === 0;
            
                        // proteins are LEAVES in cleaned graph
                        if (!isLeafNode) continue;
            
                        proteins.add(label);
                    }
            
                    edgeProteinGroups.set(cid, proteins);
                }
            
                console.log("EDGE PROTEIN GROUPS (FIXED MARKER-AWARE)", edgeProteinGroups);
            }


            //pro-step 1.9
            const subtreeProteinMap = new Map();
            if(original_newick_for_distances !== "undefined" && original_newick_for_distances)
            {
            for (const cid of children) {
                const subtree = getSubtree(cid);
                const proteins = new Set();
            
                for (const nid of subtree) {
                    if (isMarkerNode(nid)) continue;
            
                    const n = nodesDS.get(nid);
                    if (!n) continue;
            
                    // protein rule = leaf that is NOT taxon/species/internal
                    if (isLeaf(nid)) {
                        proteins.add(String(n.label || n.title || "").trim());
                    }
                }
            
                subtreeProteinMap.set(cid, proteins);
            }
            }

            
            // STEP 1.9
            //if (typeof original_newick_for_distances !== "undefined" && original_newick_for_distances) console.log(proteinDistances);//I decide not use protein distance because orig edge group is always coming from the same parent as duplication edges, and before collapse it surely was between them
            // -------------------------
            // STEP 1.9: Newick leaf order
            // -------------------------
            
            let newickLeafOrder = [];
            
            if (typeof original_newick_for_distances !== "undefined" && original_newick_for_distances) {
            
                newickLeafOrder =
                    original_newick_for_distances
                        .replace(/\([^)]*\)/g, m => m)
                        .match(/[A-Za-z0-9_.-]+(?=[:),;])/g) || [];
            
                console.log("NEWICK LEAF ORDER", newickLeafOrder);
            }

            // -------------------------
            // STEP 1.95: positions of each edge's proteins in Newick order
            // -------------------------
            
            const edgeProteinPositions = new Map();
            
            if (typeof original_newick_for_distances !== "undefined" && original_newick_for_distances) {
            
                for (const [cid, proteins] of edgeProteinGroups) {
            
                    const pos = [];
            
                    for (const p of proteins) {
                        const i = newickLeafOrder.indexOf(p);
                        if (i >= 0) pos.push(i);
                    }
            
                    pos.sort((a,b)=>a-b);
                    edgeProteinPositions.set(cid, pos);
                }
            
                console.log("EDGE PROTEIN POSITIONS", edgeProteinPositions);
            }
            

        

    function getTerminalCapital(label) {
        if (!label) return null;
        const m = String(label).match(/[A-Z]$/);
        return m ? m[0] : null;
    }

    function nextFallbackLetter(used) {
        for (let i = 0; i < 26; i++) {
            const c = String.fromCharCode(65 + i);
            if (!used.has(c)) return c;
        }
        return null;
    }



    // -------------------------
    // STEP 1: collect candidates
    // -------------------------
    const capitalMap = new Map(); // capital -> childIds[]
    const fallbackChildren = [];

    for (const cid of children) {
    
        if (origChildren.has(cid))
            continue;
    
        const node = nodesDS.get(cid);
        if (!node) continue;
    
        const cap = getTerminalCapital(node.label || node.title);
    
        if (cap) {
            if (!capitalMap.has(cap))
                capitalMap.set(cap, []);
            capitalMap.get(cap).push(cid);
        } else {
            fallbackChildren.push(cid);
        }
    }



    const usedLetters = new Set();
    const assignments = new Map(); // childId -> letter

    for (const cid of origChildren) {
    assignments.set(cid, "orig");
    }

    // -------------------------
    // STEP 2: assign canonical letters (one per capital group)
    // -------------------------
    for (const [cap, ids] of capitalMap.entries()) {
        // only one representative gets the canonical letter
        const winner = ids[0];
        assignments.set(winner, cap);
        usedLetters.add(cap);

        // others go to fallback pool
        for (let i = 1; i < ids.length; i++) {
            fallbackChildren.push(ids[i]);
        }
    }

    // -------------------------
    // STEP 3: assign fallback letters
    // -------------------------
    for (const cid of fallbackChildren) {
        const letter = nextFallbackLetter(usedLetters);
        if (!letter) break;

        assignments.set(cid, letter);
        usedLetters.add(letter);
    }

            // -------------------------
            // STEP 1.97: compare structural vs Newick-distance capital
            // -------------------------
            
            const origAlternativeCapital = new Map();
            
            if (typeof original_newick_for_distances !== "undefined" && original_newick_for_distances) {
            
                // --- build tree once ---
                //declare function parseTree(s){...}


                //const tree = parseTree(original_newick_for_distances);//done
            
                //const leafMap = new Map();//done

                function distToRoot(node){
                    let d = 0;
                    while(node){
                        d += node.len || 0;
                        node = node.parent;
                    }
                    return d;
                }
            
                
            
                function pathToRoot(node){
                    const p=[];
                    while(node){
                        p.push(node);
                        node=node.parent;
                    }
                    return p;
                }
                
                function MRCA(a,b){
                    const seen = new Set();
                    while(a){
                        seen.add(a);
                        a = a.parent;
                    }
                    while(b){
                        if(seen.has(b)) return b;
                        b = b.parent;
                    }
                    return null;
                }

                function groupMRCA(group){
                    const leaves = [...group].map(p => leafMap.get(p)).filter(Boolean);
                    if (leaves.length === 0) return null;
                    let m = leaves[0];
                    for (let i = 1; i < leaves.length; i++)
                        m = MRCA(m, leaves[i]);
                    return m;
                }

                function treeDistance(a,b){
                
                    const pathA = new Set(pathToRoot(a));
                
                    let cur = b;
                    while(cur && !pathA.has(cur)){
                        cur = cur.parent;
                    }
                
                    const lca = cur;
                    if(!lca) return Infinity;
                
                    return distToRoot(a)
                         + distToRoot(b)
                         - 2 * distToRoot(lca);
                }

                function depth(node){
                    let d=0;
                    while(node && node!==tree){
                        node=node.parent;
                        d++;
                    }
                    return d;
                }
                


                //test
                function indexLeaves(node, map = new Map()) {
                    if (!node) return map;
                
                    if (!node.children || node.children.length === 0) {
                        if (node.name) map.set(node.name, node);
                        return map;
                    }
                
                    for (const c of node.children) {
                        indexLeaves(c, map);
                    }
                
                    return map;
                }
                const leafMap = indexLeaves(tree);
                /*console.log("TOTAL LEAVES:", leafMap.size);
                const q1 = "Salvelinus_fontinalis__ca4a_CA4__XP_055797524_1__________gene_name_LOC129867998";
                const q2 = "Salvelinus_alpinus__carbonic_anhydrase_4_like__XP_071195836_1__________gene_name_LOC139537875";
                
                console.log("Q1 exists:", leafMap.has(q1));
                console.log("Q2 exists:", leafMap.has(q2));

                const n1 = leafMap.get(q1);
                const n2 = leafMap.get(q2);
                
                console.log("n1 parent exists:", !!n1?.parent);
                console.log("n2 parent exists:", !!n2?.parent);*/

                function getRoot(n){
                    while(n.parent) n = n.parent;
                    return n;
                }
                
                //console.log(getRoot(n1) === getRoot(n2));
                //console.log("MRCA:", MRCA(n1, n2)?.name || null);

                function printPath(n){
                    while(n){
                        console.log(n.name);
                        n = n.parent;
                    }
                }
                
                /*console.log("PATH 1");
                printPath(n1);
                
                console.log("PATH 2");
                printPath(n2);

                const p1 = pathToRoot(n1);
                const p2 = pathToRoot(n2);

                console.log("P1 ids:", p1.map(x => x.debugId));
                console.log("P2 ids:", p2.map(x => x.debugId));
                
                console.log("P1 near root:", p1.slice(-20).map(x => x.name));
                console.log("P2 near root:", p2.slice(-20).map(x => x.name));

                const s = new Set(p1);
                for (const x of p2)
                    if (s.has(x))
                        console.log("COMMON NODE:", x.debugId);*/

                function root(n){
                    let last = n;
                    while(n.parent){
                        last = n;
                        n = n.parent;
                    }
                    return n;
                }
                
                /*console.log(root(n1));
                console.log(root(n2));
                console.log(root(n1) === root(n2));

                const query = "LOC139537875";
                const matches = [...leafMap.keys()].filter(name => name.includes(query));
                console.log("MATCHES:", matches);*/
                //test


                
                    /*console.log("[...origChildren]")
                    console.log([...origChildren])
                    console.log("[...edgeProteinGroups]")
                    console.log([...edgeProteinGroups])*/
                    for (const origCid of origChildren) {
            
                    const origGroup = edgeProteinGroups.get(origCid);
                    if (!origGroup || origGroup.size === 0) continue;

                    //console.log(origGroup);
                    /*for (const p of origGroup)
                        console.log("orig leaf", p, leafMap.get(p)?.debugId);*/
                    

            
                    const origMRCA = groupMRCA(origGroup);
                    /*console.log("origMRCA")
                    console.log(origMRCA)*/
                    if (!origMRCA) continue;
            
                    let bestCid = null;
                    let bestScore = Infinity;
            
                    for (const otherCid of children) {
                    
                        if (origChildren.has(otherCid)) continue;
                    
                        const refGroup = edgeProteinGroups.get(otherCid);
                        if (!refGroup || refGroup.size === 0) continue;
                    
                        const refMRCA = groupMRCA(refGroup);
                    
                        /*console.log("otherCid", otherCid);
                        console.log("refGroup", [...refGroup]);
                        console.log("refMRCA", refMRCA?.debugId);*/
                    
                        if (!refMRCA) continue;
                    
                        const score = treeDistance(origMRCA, refMRCA);
                    
                        if (score < bestScore) {
                            bestScore = score;
                            bestCid = otherCid;
                        }
                    }
            
                    if (bestCid !== null) {
                        origAlternativeCapital.set(origCid, assignments.get(bestCid));
                    }
                }
            
                console.log("STEP 1.97 CLOSEST TO ORIG CAPITAL MAP (MRCA)", origAlternativeCapital);
            

            
            //the part about prepending "eldest" to capital letter of an older duplication
            
                let eldestCid = null;
                let bestDepth = Infinity;
            
                for (const cid of children) {
            
                    if (origChildren.has(cid)) continue;
            
                    const group = edgeProteinGroups.get(cid);
                    if (!group || group.size === 0) continue;
            
                    const leaves = [...group]
                        .map(p => leafMap.get(p))
                        .filter(Boolean);
            
                    if (!leaves.length) continue;
            
                    const mrca = groupMRCA(group);
                    if (!mrca) continue;
            
                    const depth = distToRoot(mrca);
            
                    if (depth < bestDepth) {
                        bestDepth = depth;
                        eldestCid = cid;
                    }
                }
            
                if (eldestCid !== null) {
                    const oldLabel = assignments.get(eldestCid);
                
                    if (oldLabel) {
                        // avoid double-prefixing
                        if (!String(oldLabel).startsWith("old")) {
                            assignments.set(eldestCid, "old" + oldLabel);
                        }
                    }
                }
            
                console.log("ELDEST EDGE:", eldestCid);
            }




    

    // -------------------------
    // STEP 3.5: refine "orig" labels
    // -------------------------
    if (typeof original_newick_for_distances !== "undefined" && original_newick_for_distances){
    for (const cid of origChildren) {
    const s = origAlternativeCapital.get(cid);
    if (s) {
        assignments.set(cid, "orig" + s);
    }
    }
    }

    // -------------------------
    // STEP 4: apply to edges
    // -------------------------
    for (const e of edges) {
        if (e.from !== parentId) continue;
        if (!assignments.has(e.to)) continue;

        edgesDS.update({
            id: e.id,
            label: assignments.get(e.to)
        });
        updateEdge(parentId, e.to); // styling only
    }

    network.redraw();
    console.log("assignLabelsForDupNode2 complete", assignments);
}



    if (asLineage)
    {
    for (const nodeId of window.__duplicationNodes || []) {
    assignLabelsForDupNode2(nodeId);}
    }
    else
    {
    for (const nodeId of window.__duplicationNodes || []) {
    assignLabelsForDupNode(nodeId);}
    }
    
}//end of function labelAllDuplicationEdges()
    
    
    

    labelAllDuplicationEdges();


//return;//prematurely interrupt execution of function markSpeciesSpecificParalogues before final edit of proteins names

console.log("DUPLICATION NODES");
console.log(window.__duplicationNodes);
console.log("===== DEFERRED DUP NAMES =====");
function finalizeDupAnnotations() {//new version
    const nodesDS = network.body.data.nodes;
    const edgesDS = network.body.data.edges;
    const incoming = {};
    const childrenMap = {};
    for (const e of edgesDS.get()) {
        if (!incoming[e.to]) incoming[e.to] = [];
        incoming[e.to].push(e.from);
        if (!childrenMap[e.from]) childrenMap[e.from] = [];
        childrenMap[e.from].push(e.to);
    }
    function getChildren(id) {
        return childrenMap[id] || [];
    }
    function getMarkerOfNode(nodeId) {
        const children = getChildren(nodeId);
        for (const c of children) {
            if (!markerIds.includes(c)) continue;
            const m = nodesDS.get(c);
            if (!m) continue;
            return String(m.label || "").trim();
        }
        return null;
    }
    function getEdge(from,to) {
        return edgesDS.get().find(
            e =>
                String(e.from) === String(from) &&
                String(e.to)   === String(to)
        );
    }
    function subtreeContains(rootId,targetId) {
        const stack = [rootId];
        const visited = new Set();
        while (stack.length) {
            const x = stack.pop();
            if (String(x) === String(targetId)) return true;
            if (visited.has(x)) continue;
            visited.add(x);
            for (const c of getChildren(x)) {
                stack.push(c);
            }
        }
        return false;
    }
    function findNodeByLabelAndMarker(label,marker) {
        for (const n of nodesDS.get()) {
            if (
                String(n.label || "").trim()
                !==
                String(label || "").trim()
            ) continue;
            const m = getMarkerOfNode(n.id);
            if (
                String(m || "").trim()
                ===
                String(marker || "").trim()
            ) {
                return n.id;
            }
        }
        return null;
    }
    function appendDupOnce(markerId,lineText,ancestorLabel,ancestorMarker) {
        const ancestorNodeId =
            findNodeByLabelAndMarker(
                ancestorLabel,
                ancestorMarker
            );
        if (!ancestorNodeId) return;
        const markerParent =
            incoming[markerId]?.[0];
        if (!markerParent) return;
        let chosenChild = null;
        for (const child of getChildren(ancestorNodeId)) {
            if (subtreeContains(child,markerParent)) {

                chosenChild = child;
                break;
            }
        }
        if (!chosenChild) return;
        const edge =
            getEdge(
                ancestorNodeId,
                chosenChild
            );
        if (!edge?.label) return;
        const dupText =
            " dup" + String(edge.label).trim();
        const markerNode =
            nodesDS.get(markerId);
        if (!markerNode) return;
        const currentLabel =
            String(markerNode.label || "");
        const replacement =
            lineText.includes(dupText)
            ? lineText
            : lineText + dupText;
        nodesDS.update({
            id: markerId,
            label: currentLabel.replace(
                lineText,
                replacement
            )
        });
    }
    // -----------------------------
    // non-orig lines
    // -----------------------------
    for (const item of window.__deferredDupNames || []) {
        appendDupOnce(
            item.markerId,
            item.updatedLine,
            item.ancestorLabel,
            item.ancestorMarker
        );
    }
    // -----------------------------
    // orig lines
    // -----------------------------
    for (const item of window.__deferredOrigForDup || []) {
    //({markerId,line_plus_addition,parentId,foundNodeId,ancestorLabelNow,parentMarker});
    console.log(item.markerId,
            item.line_plus_addition,
            item.ancestorLabelNow,
            item.parentMarker)
        appendDupOnce(
            item.markerId,
            item.line_plus_addition,
            item.ancestorLabelNow,
            item.parentMarker
        );
    }
}//end of finalizeDupAnnotations() (new version)
finalizeDupAnnotations()
    network.redraw();

    //console.log("stop all execution of markSpeciesSpecificParalogues")
    // to stop execution of the rest of the function markSpeciesSpecificParalogues
    // ----------------------------------
// ENLARGE DUPLICATION NODE LABELS
// ----------------------------------
for (const nodeId of (window.__duplicationNodes || [])) {
    const node = nodesDS.get(nodeId);
    if (!node) continue;
    // store original font once
    if (!window.__originalFonts) window.__originalFonts = {};
    if (!window.__originalFonts[nodeId]) {
        window.__originalFonts[nodeId] = node.font || {
            size: 14,
            color: "#000000"
        };
    }
    function getChildren(id) {
    const edges = network.body.data.edges.get();
    return edges
        .filter(e => e.from === id)
        .map(e => e.to);
}
const children = getChildren(nodeId);
// check if ANY child is also duplication node
const hasDupChild = children.some(c =>
    window.__duplicationNodes.has(c)
);

// font size rule
const fontSize = hasDupChild ? 40 : 25;
const fontColor = hasDupChild ? "darkred" : "#800000";
    nodesDS.update({
        id: nodeId,
        font: {
            size: fontSize,          // adjust as desired
            color: fontColor,
            strokeWidth: 4,
            strokeColor: "white",
            bold: true
        }
    });
}
    //end pass 4
console.log("window.window.__leafNodes")
console.log(window.window.__leafNodes)
if (!explanations) {
    const originalLeafNodes = window.__leafNodes || [];
    const nodes = nodesDS.get();
    const edges = edgesDS.get();
    // -------------------------
    // helpers
    // -------------------------
    function isMarker(id) {
        return markerIds.includes(id);
    }
    function getParentMap() {
        const map = new Map();
        for (const e of edges) {
            if (!map.has(e.to)) map.set(e.to, []);
            map.get(e.to).push(e.from);
        }
        return map;
    }
    const parentMap = getParentMap();
    function getPath(id) {
        const path = [];
        let cur = id;
        while (cur) {
            path.push(cur);
            const parents = parentMap.get(cur);
            cur = parents?.[0] ?? null;
        }
        return path;
    }
    function getEdgeLabel(from, to) {
        const e = edges.find(x => x.from === from && x.to === to);
        return e?.label || null;
    }
    function getNodeLabel(id) {
        const n = nodesDS.get(id);
        return n ? (n.label || n.title || "") : "";
    }
    function getMarkerOf(id) {
        const children = getChildren(id) || [];
        return children.find(isMarker) || null;
    }
    // -------------------------
    // main loop
    // -------------------------
    for (const leafNodeId of originalLeafNodes) {
        const path = getPath(leafNodeId);
        let hasAnyLabeledEdge = false;
        const segments = [];
        // -------------------------
        // build edge-based name
        // -------------------------
        for (let i = 0; i < path.length - 1; i++) {
            const child = path[i];
            const parent = path[i + 1];
            const edgeLabel = getEdgeLabel(parent, child);
            if (!edgeLabel) continue;
            hasAnyLabeledEdge = true;
            const dupNode = nodesDS.get(parent);
            const dupLabel = dupNode?.label || "dup";
            
            // try to get marker label
            let markerPart = null;
            
            const markerChild = getChildren(parent)?.find(c => markerIds.includes(c));
            
            if (markerChild) {
                const m = nodesDS.get(markerChild);
                const t = String(m?.label || "").trim();
            
                if (t && t !== "orig") {
                    markerPart = t;
                }
            }
            
            // build label
            let leftSide = dupLabel;
            
            if (markerPart) {
                leftSide = `${dupLabel} ${markerPart}`;
            }
            
            segments.push(`${leftSide} dup ${edgeLabel}`);
        }
        // -------------------------
        // marker handling
        // -------------------------
        let markerId = getMarkerOf(leafNodeId);
        let suffix = null;
        if (markerId) {
            const markerNode = nodesDS.get(markerId);
            const lines = String(markerNode?.label || "").split("\\n");
            for (const l of lines) {
                const t = String(l).trim();
                if (t && !t.startsWith("(")) {
                    suffix = t;
                }
            }
        }
        // create marker if missing but needed
        if (!markerId && hasAnyLabeledEdge) {
        
            const node = nodesDS.get(leafNodeId);
            if (!node) continue;
        
            const x = node.x ?? 0;
            const y = node.y ?? 0;
        
            markerId = "marker_" + leafNodeId + "_" + Math.random();
        
            nodesDS.add({
                id: markerId,
                label: "",
                x: x + 15,
                y: y + 15,
                shape: "box",
                size: 12,
                color: {
                    background: "lightgreen",
                    border: "green"
                },
                font: {
                    size: 10,
                    color: "black"
                }
            });
        
            edgesDS.add({
                from: leafNodeId,
                to: markerId,
                color: "green"
            });
        
            markerIds.push(markerId);
        }
        // -------------------------
        // final label construction
        // -------------------------
        segments.reverse();
        let name = segments.join(", ");
        if (suffix) {
            name += " " + suffix;
        }
        if (markerId) {
            nodesDS.update({
                id: markerId,
                label: name
            });
        }
    }
}
    // =============================
// FINAL CLEANUP (RUN ONCE)
// =============================
if (!explanations) {
    // 👉 ONLY AFTER DEBUG OUTPUT, THEN CLEAN

    const markerIds = window.__speciesMarkers || [];
    const nodesDS = network.body.data.nodes;
    const edgesDS = network.body.data.edges;

    const toRemoveNodes = [];
    const toRemoveEdges = [];

    const leafSet = new Set(window.__leafNodes || []);
    const dupSet  = new Set(window.__duplicationNodes || []);

    for (const mid of markerIds) {

        const parentEdge = edgesDS.get().find(e => e.to === mid);
        if (!parentEdge) continue;

        const parentId = parentEdge.from;

        // KEEP rule
        const keep =
            leafSet.has(parentId) ||
            dupSet.has(parentId);

        const lbl = String(nodesDS.get(mid)?.label || "").trim();

        // remove ONLY if not kept AND no suffix marker line (non-bracket, ending capital rule)
        if (!keep && !/[A-Z]$/.test(lbl)) {
            toRemoveNodes.push(mid);
        }
    }

    for (const e of edgesDS.get()) {
        if (toRemoveNodes.includes(e.from) || toRemoveNodes.includes(e.to)) {
            toRemoveEdges.push(e.id);
        }
    }

    edgesDS.remove(toRemoveEdges);
    nodesDS.remove(toRemoveNodes);

    window.__speciesMarkers =
        (window.__speciesMarkers || []).filter(id => !toRemoveNodes.includes(id));
}
}
//end of function markSpeciesSpecificParalogues

function removeSpeciesSpecificParalogueMarkers() {
    const nodesDS = network.body.data.nodes;
    const edgesDS = network.body.data.edges;
    const markerIds = nodesDS.get()
    .filter(n =>
        String(n.id).startsWith("marker_")
    )
    .map(n => n.id);
    const markerSet = new Set(markerIds);
function getDupNodes(edgesDS) {
    const dupNodes = new Set();
    for (const e of edgesDS.get()) {
        if (e.label &&(/^[A-Z]$/.test(String(e.label).trim()))) {
            dupNodes.add(e.from);
            dupNodes.add(e.to);
        }
    }
    return dupNodes;
}
const dupNodes = getDupNodes(edgesDS);
console.log(
    "dupNodes"
);
console.log(
    dupNodes
);
for (const nodeId of dupNodes) {
    const node = nodesDS.get(nodeId);
    if (!node) continue;
    nodesDS.update({
        id: nodeId,
        font: {
            size: 14,
            color: "#000000",
            strokeWidth: 0,
            strokeColor: "#000000"
        }
    });
}
    // -------------------------
    // remove marker edges
    // -------------------------
    const markerEdges = edgesDS.get().filter(e =>
        markerSet.has(e.from) || markerSet.has(e.to)
    );
    edgesDS.remove(markerEdges.map(e => e.id));
    nodesDS.remove(markerIds);
    const duplicationEdges = edgesDS.get().filter(e => {
    const lbl = String(e.label || "").trim();
    return /^[A-Z]$/.test(lbl) ||
           /^orig[A-Z]$/.test(lbl) ||
           /^old[A-Z]$/.test(lbl)||
           /^orig$/.test(lbl);
});
    // -------------------------
    // RESET DUPLICATION EDGE VISUALS
    // -------------------------
    for (const edge of duplicationEdges) {
    edgesDS.update({
        id: edge.id,
        label: null,
        color: {
            color: "#000000",
            highlight: "#000000",
            hover: "#000000"
        },
        width: 1,
        arrows: {
            to: {
                enabled: true,
                scaleFactor: 1
            }
        },
        font: {
            color: "#000000",
            size: 5,
            strokeWidth: 0
        }
    });
}
// geneIds must already exist from your gene tree extraction step
//const edgesDS = network.body.data.edges;
//const nodesDS = network.body.data.nodes;
// ---------------------------
// 1. find gene seed
// ---------------------------
function isListExpression(title) {
    if (!title) return false;
    const t = String(title).trim();
    return (
        (t.startsWith("[") && t.endsWith("]")) ||
        (t.startsWith("(") && t.endsWith(")")) ||
        t.includes(",") ||
        t.includes(";")
    );
}
const nodes = nodesDS.get();
let geneSeed = null;
for (const n of nodes) {
    if (isListExpression(n.title || n.label)) {
        geneSeed = n.id;
        break;
    }
}
if (!geneSeed) {
    console.log("No gene tree detected");
    return;
}
// ---------------------------
// 2. collect gene tree nodes
// ---------------------------
const adj = {};
for (const e of edgesDS.get()) {
    if (!adj[e.from]) adj[e.from] = [];
    if (!adj[e.to]) adj[e.to] = [];
    adj[e.from].push(e.to);
    adj[e.to].push(e.from);
}
const geneSet = new Set();
const stack = [geneSeed];
while (stack.length) {
    const id = stack.pop();
    if (geneSet.has(id)) continue;
    geneSet.add(id);
    for (const n of (adj[id] || [])) {
        stack.push(n);
    }
}
// ---------------------------
// 3. log labeled edges in gene tree
// ---------------------------
const labeledGeneEdges = edgesDS.get().filter(e =>
    geneSet.has(e.from) &&
    geneSet.has(e.to) &&
    e.label &&
    String(e.label).trim() !== ""
);
    // -------------------------
    // reset globals
    // -------------------------
    window.__lcaEdgeLabels = {};
    window.__speciesMarkers = [];
// force vis.js to rebuild everything, even coordinates
/*network.setData({
    nodes: nodesDS,
    edges: edgesDS
});*/
    network.redraw();
    //end of function removeSpeciesSpecificParalogueMarkers()
}
//end of add paralogy markers





function collapseGenePassthroughNodes() {
    const nodesDS = network.body.data.nodes;
    const edgesDS = network.body.data.edges;
    let changed = true;
    while (changed) {
        changed = false;
        const edges = edgesDS.get();
        const childrenMap = {};
        const parentMap = {};
        for (const e of edges) {
            if (!childrenMap[e.from]) {
                childrenMap[e.from] = [];
            }
            childrenMap[e.from].push(e.to);
            parentMap[e.to] = e.from;
        }
        for (const parentId of Object.keys(childrenMap)) {
            const children =
                childrenMap[parentId] || [];
            // parent must have exactly one child
            if (children.length !== 1)
                continue;
            const childId = children[0];
            const parentNode =
                nodesDS.get(parentId);
            const childNode =
                nodesDS.get(childId);
            if (!parentNode || !childNode)
                continue;
            const parentLabel =
                String(parentNode.label || "").trim();
            const childLabel =
                String(childNode.label || "").trim();
            // labels must match exactly
            if (parentLabel !== childLabel)
                continue;
            const grandChildren =
                childrenMap[childId] || [];
            console.log(
                "COLLAPSING REDUNDANT NODE",
                parentId,
                childId,
                parentLabel
            );
            // remove edge parent -> child
            const edgePC =
                edges.find(
                    e =>
                        String(e.from) === String(parentId) &&
                        String(e.to) === String(childId)
                );
            if (edgePC) {
                edgesDS.remove(edgePC.id);
            }
            // reconnect grandchildren
            for (const gcId of grandChildren) {
                const edgeCG =
                    edges.find(
                        e =>
                            String(e.from) === String(childId) &&
                            String(e.to) === String(gcId)
                    );
                if (edgeCG) {
                    edgesDS.remove(edgeCG.id);
                }

                edgesDS.add({
                    from: parentId,
                    to: gcId
                });
            }
            // if child is a leaf, simply delete it
            nodesDS.remove(childId);
            changed = true;
            break;
        }
    }
    network.redraw();
    console.log("collapseGenePassthroughNodes finished");
}
function loadDrawingWithCreation() {
    const input = document.getElementById("fileInput");
    input.onchange = function(e) {
        const file = e.target.files[0];
        if (!file) return;
        const reader = new FileReader();
        reader.onload = function(ev) {
            const data =
                JSON.parse(ev.target.result);
            const nodesDS =
                network.body.data.nodes;
            const edgesDS =
                network.body.data.edges;
            // create missing + update existing
            nodesDS.update(data.nodes || []);
            edgesDS.update(data.edges || []);
            collapseGenePassthroughNodes();
            network.redraw();
        };
        reader.readAsText(file);
    };
    input.click();
}
function removeEverything() {
    const nodesDS = network.body.data.nodes;
    const edgesDS = network.body.data.edges;
    edgesDS.clear();
    nodesDS.clear();
    // reset globals used elsewhere
    window.__speciesMarkers = [];
    window.__leafNodes = new Set();
    window.__duplicationNodes = new Set();
    window.__lcaEdgeLabels = {};
    window.__originalFonts = {};
    network.redraw();
}


function addNodeWithLabelAndParent() {

    const nodesDS = network.body.data.nodes;
    const edgesDS = network.body.data.edges;

    const selected = network.getSelectedNodes();
    if (!selected || selected.length !== 1) {
        alert("Select exactly one parent node");
        return;
    }

    const parentId = selected[0];
    const parent = nodesDS.get(parentId);
    if (!parent) return;

    const label = prompt("Enter node label:");
    if (!label) return;

    const newId = "node_" + Date.now();

    // -----------------------------------
    // FULL SAFE CLONE (IMPORTANT PART)
    // -----------------------------------
    const base = nodesDS.get(parentId);

    const newNode = {
        ...base,          // 🔥 FULL VIS STYLE CLONE (fixes invisibility)
        id: newId,
        label: label,
        title: label,

        // prevent hidden inheritance bugs
        x: parent.x + 80,
        y: parent.y + 80,

        // safety overrides (VERY IMPORTANT in vis.js)
        hidden: false,
        physics: false
    };

    nodesDS.add(newNode);

    // -----------------------------------
    // parent → child edge
    // -----------------------------------
    edgesDS.add({
        from: parentId,
        to: newId,
        arrows: { to: { enabled: true } }
    });

    network.redraw();

    console.log("Created node:", parentId, "→", newId);
}

function addNodeWithLabelAndChild() {
    const nodesDS = network.body.data.nodes;
    const edgesDS = network.body.data.edges;

    const selected = network.getSelectedNodes();
    if (selected.length !== 1) {
        alert("Select exactly one node (child).");
        return;
    }

    const childId = selected[0];
    const childNode = nodesDS.get(childId);
    if (!childNode) return;

    const label = prompt("Enter label for new parent node:");
    if (!label) return;

    const newId = "node_" + Date.now();

    // 🔥 CRITICAL FIX: clone full styling from existing node
    const styleSource =
        nodesDS.get(childId) ||
        nodesDS.get()[0];

    const newNode = {
        ...styleSource,   // copy ALL styling (shape, font, color, etc.)
        id: newId,
        label: label,
        title: label,

        // position above child
        x: childNode.x,
        y: childNode.y - 120
    };

    nodesDS.add(newNode);

    // reconnect as parent
    edgesDS.add({
        from: newId,
        to: childId,
        arrows: { to: { enabled: true } }
    });

    network.redraw();
}




function findGeneTreeNodesByLabel() {
    const q = document.getElementById("findGeneLabelInput").value.trim();const nodes = network.body.data.nodes.get(), edges = network.body.data.edges.get();const isList = t => t && ((t=String(t).trim()), (t.startsWith("[")&&t.endsWith("]")) || (t.startsWith("(")&&t.endsWith(")")) || t.includes(",") || t.includes(";"));const seed = nodes.find(n => isList(n.title || n.label));
    if (!seed) return alert("No gene tree");const adj = {}, seen = new Set(), stack = [seed.id];
    for (const e of edges) { (adj[e.from] ??= []).push(e.to); (adj[e.to] ??= []).push(e.from); }
    while (stack.length) {
        const id = stack.pop();
        if (seen.has(id)) continue;
        seen.add(id);
        for (const x of (adj[id] || [])) stack.push(x);}
    const ids = nodes.filter(n =>
        seen.has(n.id) &&
        String(n.label || n.title || "").trim() === q
    ).map(n => n.id);
    ids.forEach(id => {
    const node = network.body.data.nodes.get(id);
    if (!node) return;

    const w = Math.max(
        20,
        String(node.label || "").length * 5
    );

    objects.push({
        type: "stroke",
        color: "red",
        size: 20,
        points: [
            { x: node.x - w, y: node.y + 12 },
            { x: node.x + w, y: node.y + 12 }
        ]
    });
});

redraw();
    console.log("MATCHES", q, ids);
    if (!ids.length) alert("No matches");
}



function copySelectedSubtrees() {

    const nodesDS = network.body.data.nodes;
    const edgesDS = network.body.data.edges;

    const selected = network.getSelectedNodes();

    if (!selected.length) {
        alert("Select one or more nodes.");
        return;
    }

    const selectedSet = new Set(selected);

    // children map
    const children = {};

    for (const e of edgesDS.get()) {

        if (!children[e.from])
            children[e.from] = [];

        children[e.from].push(e.to);

    }

    //--------------------------------------------------
    // collect descendants of every selected node
    //--------------------------------------------------

    const copiedNodes = new Set();

    function dfs(id) {

        if (copiedNodes.has(id))
            return;

        copiedNodes.add(id);

        for (const c of (children[id] || []))
            dfs(c);

    }

    for (const r of selected)
        dfs(r);

    //--------------------------------------------------
    // determine copied roots
    //--------------------------------------------------

    const copiedRoots = [];

    for (const id of selected) {

        const incoming =
            edgesDS.get().find(e =>
                e.to === id &&
                copiedNodes.has(e.from)
            );

        if (!incoming)
            copiedRoots.push(id);

    }

    //--------------------------------------------------
    // copy node objects
    //--------------------------------------------------

    const nodeObjects =
        [...copiedNodes].map(id =>
            structuredClone(nodesDS.get(id))
        );

    //--------------------------------------------------
    // copy edge objects
    //--------------------------------------------------

    const edgeObjects =
        edgesDS.get()
        .filter(e =>
            copiedNodes.has(e.from) &&
            copiedNodes.has(e.to)
        )
        .map(e => structuredClone(e));

    //--------------------------------------------------
    // origin
    //--------------------------------------------------

    const first =
        nodesDS.get(copiedRoots[0]);

    window.__copiedSubtree = {

        nodes: nodeObjects,

        edges: edgeObjects,

        roots: copiedRoots,

        originX: first.x,

        originY: first.y

    };

    console.log(
        "Copied",
        nodeObjects.length,
        "nodes"
    );
}
function pasteCopiedSubtrees() {

    const clip = window.__copiedSubtree;

    if (!clip) {
        alert("Clipboard empty.");
        return;
    }

    const nodesDS = network.body.data.nodes;
    const edgesDS = network.body.data.edges;

    const selected =
        network.getSelectedNodes();

    if (selected.length > 1) {
        alert("Select at most one parent.");
        return;
    }

    let pasteX;
    let pasteY;
    let parentId = null;

    if (selected.length === 1) {

        parentId = selected[0];

        const p = nodesDS.get(parentId);

        pasteX = p.x + 150;
        pasteY = p.y + 150;

    }
    else {

        pasteX = clip.originX + 150;
        pasteY = clip.originY + 150;

    }

    //--------------------------------------------------
    // new ids
    //--------------------------------------------------

    const idMap = {};

    for (const n of clip.nodes) {

        idMap[n.id] =
            n.id +
            "_copy_" +
            Date.now() +
            "_" +
            Math.floor(Math.random()*1000000);

    }

    //--------------------------------------------------
    // add nodes
    //--------------------------------------------------

    for (const oldNode of clip.nodes) {

        const node =
            structuredClone(oldNode);

        node.id = idMap[oldNode.id];

        node.x =
            pasteX +
            (oldNode.x - clip.originX);

        node.y =
            pasteY +
            (oldNode.y - clip.originY);

        nodesDS.add(node);

    }

    //--------------------------------------------------
    // add edges
    //--------------------------------------------------

    for (const oldEdge of clip.edges) {

        const edge =
            structuredClone(oldEdge);

        edge.id = undefined;

        edge.from =
            idMap[oldEdge.from];

        edge.to =
            idMap[oldEdge.to];

        edgesDS.add(edge);

    }

    //--------------------------------------------------
    // attach copied roots
    //--------------------------------------------------

    if (parentId) {

        for (const r of clip.roots) {

            edgesDS.add({

                from: parentId,

                to: idMap[r],

                arrows: { to: { enabled: true } }

            });

        }

    }

    network.redraw();

    console.log(
        "Pasted",
        clip.nodes.length,
        "nodes"
    );

}



function stripImageFromSelectedNodes() {

    const nodesDS = network.body.data.nodes;

    const selected = network.getSelectedNodes();

    if (!selected.length) {
        alert("Select one or more nodes.");
        return;
    }

    let changed = 0;

    for (const id of selected) {

        const node = nodesDS.get(id);
        if (!node) continue;

        // Skip nodes that are not image nodes
        if (
            node.shape !== "image" &&
            node.shape !== "img" &&
            !("image" in node) &&
            !("img" in node)
        ) {
            continue;
        }

        const pos = network.getPositions([id])[id];
        const updated = { ...node };
        updated.shape = "box";
        delete updated.image;
        delete updated.img;
        // Preserve current location
        updated.x = pos.x;
        updated.y = pos.y;
        nodesDS.update(updated);

        changed++;
    }

    network.redraw();

    console.log("Stripped images from", changed, "node(s).");
}

function copyTitlesOfLeaves() {

    const selected = network.getSelectedNodes();

    const nodesDS = network.body.data.nodes;

    const titles = [];

    for (const id of selected) {

        const node = nodesDS.get(id);

        if (!node) continue;

        // A leaf has no outgoing children
        const children = network.body.data.edges.get({
            filter: e => e.from === id
        });

        if (children.length !== 0) continue;

        const title = String(node.title || "").trim();

        if (!title) continue;

        titles.push(">" + title);
    }

    const text = titles.join("\\n");

    navigator.clipboard.writeText(text);

    console.log("Copied to clipboard:");
    console.log(text);
}

function alignGenesToLineage(MOVE_ONE_AT_A_TIME = false,noncrowding_radius="""+f"""{noncrowding_radius}"""+""") {
    function isIntegerNode(node) {
        const label = String(node.label || "").trim();
        const title = String(node.title || "").trim();
        return (
            /^\d+$/.test(label) &&
            /^\d+$/.test(title)
        );
    }
    const nodesDS = network.body.data.nodes;
    const nodes = nodesDS.get();
    // ----------------------------
    // helpers
    // ----------------------------
    function isListExpression(title) {
        if (!title) return false;
        const t = String(title).trim();
        return (
            (t.startsWith("[") && t.endsWith("]")) ||
            (t.startsWith("(") && t.endsWith(")")) ||
            t.includes(",") ||
            t.includes(";")
        );
    }
    function norm(v) {
        return String(v || "").trim();
    }
    // build adjacency (UNDIRECTED)
    const edges = network.body.data.edges.get();
    const adj = {};
    for (const e of edges) {
        if (!adj[e.from]) adj[e.from] = [];
        if (!adj[e.to]) adj[e.to] = [];
        adj[e.from].push(e.to);
        adj[e.to].push(e.from);
    }
    // directed children map
    const childrenMap = {};
    for (const e of edges) {
        if (!childrenMap[e.from]) {
            childrenMap[e.from] = [];
        }
        childrenMap[e.from].push(e.to);
    }
    function isLeaf(id) {
        return !childrenMap[id] || childrenMap[id].length === 0;
    }
    function getSubtree(rootId) {
        const result = [];
        const stack = [rootId];
        while (stack.length) {
            const id = stack.pop();
            result.push(id);
            const children =
                childrenMap[id] || [];
            for (const c of children) {
                stack.push(c);
            }
        }
        return result;
    }
    // collect FULL connected gene component
    function collectComponent(startId) {
        const stack = [startId];
        const visited = new Set();
        const result = [];
        while (stack.length) {
            const id = stack.pop();
            if (visited.has(id)) continue;
            visited.add(id);
            result.push(id);
            const neigh = adj[id] || [];
            for (const n of neigh) {
                stack.push(n);
            }
        }
        return result;
    }
    // find gene seed
    let geneSeed = null;
    for (const n of nodes) {
        if (isListExpression(n.title || n.label)) {
            geneSeed = n.id;
            break;
        }
    }
    if (!geneSeed) {
        console.log("No gene tree detected");
        return;
    }
    // FULL GENE TREE
    const geneNodeIds = collectComponent(geneSeed);
    const geneSet = new Set(geneNodeIds);
    // lineage lookup
    const lineageMap = new Map();
    for (const n of nodes) {
        if (geneSet.has(n.id)) {
            continue;
        }
        const key = norm(n.title || n.label);
        if (!lineageMap.has(key)) {
            lineageMap.set(key, []);
        }
        lineageMap.get(key).push(n);
    }
    // occupancy
    const occupied = new Set();
    for (const n of nodes) {
        occupied.add(
            `${Math.round(n.x)}_${Math.round(n.y)}`
        );
    }
    function isFree(x, y) {
        return !occupied.has(
            `${Math.round(x)}_${Math.round(y)}`
        );
    }
    function occupy(x, y) {
        occupied.add(
            `${Math.round(x)}_${Math.round(y)}`
        );
    }
    function findFreeSpot(x, y) {
        let nx = x;
        let ny = y;
        while (!isFree(nx, ny)) {
            nx += """+f"""{noncrowding_radius}"""+""";
            ny += """+f"""{noncrowding_radius}"""+""";
        }
        return { x: nx, y: ny };
    }
    // remembers how much each node moved
    const movementMap = new Map();
    // ----------------------------
    // alignment
    // ----------------------------
    let moved = 0;
    for (const id of geneNodeIds) {
        const gene = nodesDS.get(id);
        if (!gene) continue;
        const geneLabel =
            norm(gene.label || gene.title);
        const targets =
            lineageMap.get(geneLabel);
        // NORMAL MATCH
        if (targets && targets.length > 0) {
            const target = targets[0];
            const oldX = gene.x;
            const oldY = gene.y;
            const pos = findFreeSpot(
                target.x,
                target.y
            );
            const dx = pos.x - oldX;
            const dy = pos.y - oldY;
            nodesDS.update({
                id,
                x: pos.x,
                y: pos.y
            });
            movementMap.set(id, {
                dx,
                dy
            });
            occupy(pos.x, pos.y);
            moved++;
            console.log(
                "Moved matched:",
                id,
                geneLabel
            );
            if (
                MOVE_ONE_AT_A_TIME &&
                moved >= 1
            ) {
                network.redraw();
                return;
            }
            continue;
        }
        // INTEGER NODE SUBTREE MOVE
        if (isIntegerNode(gene)) {
            const parentEdge =
                edges.find(e => e.to === id);
            if (!parentEdge) {
                continue;
            }
            const parentId =
                parentEdge.from;
            const parentMove =
                movementMap.get(parentId);
            if (!parentMove) {
                continue;
            }
            const subtree =
                getSubtree(id);
            for (const sid of subtree) {
                const node =
                    nodesDS.get(sid);
                if (!node) continue;
                nodesDS.update({
                    id: sid,
                    x: node.x + parentMove.dx,
                    y: node.y + parentMove.dy
                });
            }
            moved++;
            console.log(
                "Moved integer subtree:",
                id,
                "size:",
                subtree.length,
                "dx:",
                parentMove.dx,
                "dy:",
                parentMove.dy
            );
            if (
                MOVE_ONE_AT_A_TIME &&
                moved >= 1
            ) {
                network.redraw();
                return;
            }
            continue;
        }
        // LEAF HANDLING
        if (isLeaf(id)) {
            const parentEdge =
                edges.find(e => e.to === id);
            if (!parentEdge) continue;
            const parentId =
                parentEdge.from;
            const parentNode =
                nodesDS.get(parentId);
            if (!parentNode) continue;
            const siblings =
                (childrenMap[parentId] || [])
                .filter(x => isLeaf(x));
            const index =
                siblings.indexOf(id);
            let newX =
                parentNode.x + 120;
            let newY =
                parentNode.y;
            if (index === 0)
                newY -= 40;
            else
                newY += 40;
            const pos =
                findFreeSpot(newX, newY);
            nodesDS.update({
                id,
                x: pos.x,
                y: pos.y
            });
            occupy(pos.x, pos.y);
            moved++;
            console.log(
                "Moved leaf:",
                id
            );
            if (
                MOVE_ONE_AT_A_TIME &&
                moved >= 1
            ) {
                network.redraw();
                return;
            }
        }
    }
    network.redraw();
    console.log(
        "Alignment complete. moved =",
        moved
    );
}
        //END OF ALIGN GENES TO LINEAGE
        window.setMode = setMode;
        window.stretchX = stretchX;
        window.stretchY = stretchY;





        </script>
        <!-- <div style="position:relative; z-index:9999; margin:10px; display:flex; align-items:center; gap:8px; flex-wrap:wrap;"> -->
        <div id="controls" style="
    position: fixed;
    top: 10px;
    left: 10px;
    z-index: 10000000;
    background: white;
    padding: 6px;
    border-radius: 8px;
">
            <!-- stretch controls -->
            <button onclick="stretchX(1.2)">Stretch X</button>
            <button onclick="stretchX(0.8)">Compress X</button>
            <button onclick="stretchY(1.2)">Stretch Y</button>
            <button onclick="stretchY(0.8)">Compress Y</button>
        
            <!-- separator (visual only) -->
            <span style="width:2px; height:24px; background:#ccc; margin:0 6px;"></span>
        
            <!-- mode controls -->

            <button class="mode-btn" data-mode="draw" onclick="setMode('draw')">✏️ Draw</button>
            <button class="mode-btn" data-mode="text" onclick="setMode('text')">🔤 Text</button>
            <button class="mode-btn" data-mode="move" onclick="setMode('move')">🖐️ Move</button>
            <button class="mode-btn" data-mode="erase" onclick="setMode('erase')">🧽 Erase</button>
            <button class="mode-btn" data-mode="pan" onclick="setMode('pan')">🧭 Pan</button>
            <button class="mode-btn" data-mode="lasso" onclick="setMode('lasso')">🪢 Lasso</button>
            <button class="mode-btn" data-mode="resize" onclick="setMode('resize')">📐 Resize</button>
            <span style="margin-left:10px;">🎨</span>
            <input type="color" id="colorPicker" value="#0000ff" 
                   onchange="setColor(this.value)" 
                   style="width:32px; height:24px; padding:0; border:none;">


            <button onclick="changeBrushSize(1)">Brush +</button>
<button onclick="changeBrushSize(-1)">Brush -</button>
<span id="brushIndicator">Size: 2</span>

            
            <button onclick="saveDrawing()">💾 Save</button>
            <button onclick="loadDrawing()">📂 Load</button>
            <button onclick="alignGenesToLineage()">🧬superimpose genes>taxa</button>
            <button onclick="copyTitlesOfLeaves()">📋Copy fasta ids</button>
            <button
    onclick="removeSelectedNodes()"
    style="font-size: 0.5em;"
>
    ❌ Remove selected nodes
</button>

<button
    onclick="removeNotSelectedNodes()"
    style="font-size: 0.5em;"
>
    🗑 Remove not selected nodes
</button>
            <input type="file" id="fileInput" style="display:none" accept=".json">

            <div><span id="modeIndicator">Mode: pan</span>&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;In pan mode: SHIFT to rectangle select multiple nodes, CTRL to click select multiple nodes</div><button onclick="dumpGeneTreeInfo()">
    🧬 Dump gene tree
</button>
<button onclick="markSpeciesSpecificParalogues({explanations:true,asLineage:false})">
    🧬 Add gene names (with explanations) (<span style="color:green;">newick style</span>)
</button>
<button onclick="markSpeciesSpecificParalogues({explanations:false,asLineage:false})">
    🧬 Add gene names (<span style="color:green;">newick style</span>)
</button>
<button onclick="markSpeciesSpecificParalogues({explanations:true,asLineage:true})">
    🧬 Add gene names (with explanations) (<span style="color:red;">lineage style</span>)
</button>
<button onclick="markSpeciesSpecificParalogues({explanations:false,asLineage:true})">
    🧬 Add gene names (<span style="color:red;">lineage style</span>)
</button>
<button id="simplificationModeBtn" style="font-size:10px;">
All Simplifications
</button>
<script>
document.getElementById("simplificationModeBtn").onclick = function () {

    simplificationMode = (simplificationMode + 1) % 12;

    // ----------------------------------------
    // STRICT MODES 0–5
    // ----------------------------------------

    if (simplificationMode === 0) {
        oneSimplificationTypeAtATime = false;
        careful = false;
        forbidRelayout = false;
        lessAggressive = false;

        this.textContent = "All Simplifications";
    }

    else if (simplificationMode === 1) {
        oneSimplificationTypeAtATime = true;
        careful = false;
        forbidRelayout = false;
        lessAggressive = false;

        this.textContent = "One Simplification Type At A Time";
    }

    else if (simplificationMode === 2) {
        oneSimplificationTypeAtATime = true;
        careful = true;
        forbidRelayout = false;
        lessAggressive = false;

        this.textContent =
            "One Simplification Type At A Time (careful)";
    }

    else if (simplificationMode === 3) {
        oneSimplificationTypeAtATime = false;
        careful = false;
        forbidRelayout = true;
        lessAggressive = false;

        this.textContent =
            "All Simplifications (no relayout)";
    }

    else if (simplificationMode === 4) {
        oneSimplificationTypeAtATime = true;
        careful = false;
        forbidRelayout = true;
        lessAggressive = false;

        this.textContent =
            "One Simplification Type At A Time (no relayout)";
    }

    else if (simplificationMode === 5) {
        oneSimplificationTypeAtATime = true;
        careful = true;
        forbidRelayout = true;
        lessAggressive = false;

        this.textContent =
            "One Simplification Type At A Time (careful) (no relayout)";
    }

    // ----------------------------------------
    // LESS AGGRESSIVE MODES 6–11
    // ----------------------------------------

    else if (simplificationMode === 6) {
        oneSimplificationTypeAtATime = false;
        careful = false;
        forbidRelayout = false;
        lessAggressive = true;

        this.textContent =
            "All Simplifications (less aggressive)";
    }

    else if (simplificationMode === 7) {
        oneSimplificationTypeAtATime = true;
        careful = false;
        forbidRelayout = false;
        lessAggressive = true;

        this.textContent =
            "One Simplification Type At A Time (less aggressive)";
    }

    else if (simplificationMode === 8) {
        oneSimplificationTypeAtATime = true;
        careful = true;
        forbidRelayout = false;
        lessAggressive = true;

        this.textContent =
            "One Simplification Type At A Time (careful) (less aggressive)";
    }

    else if (simplificationMode === 9) {
        oneSimplificationTypeAtATime = false;
        careful = false;
        forbidRelayout = true;
        lessAggressive = true;

        this.textContent =
            "All Simplifications (less aggressive) (no relayout)";
    }

    else if (simplificationMode === 10) {
        oneSimplificationTypeAtATime = true;
        careful = false;
        forbidRelayout = true;
        lessAggressive = true;

        this.textContent =
            "One Simplification Type At A Time (less aggressive) (no relayout)";
    }

    else if (simplificationMode === 11) {
        oneSimplificationTypeAtATime = true;
        careful = true;
        forbidRelayout = true;
        lessAggressive = true;

        this.textContent =
            "One Simplification Type At A Time (careful) (less aggressive) (no relayout)";
    }
};
</script>
<button onclick="removeSpeciesSpecificParalogueMarkers()">
    ❌ Remove species markers
</button>
<button onclick="loadDrawingWithCreation()">
    📂➕ Load with creation
</button>
<button onclick="addNodeWithLabelAndChild()">
    ➕ Add node with label(select child)
</button>
<button onclick="addNodeWithLabelAndParent()">
    ➕ Add node with label(select parent)
</button>
<button id="selectedIdBtn">Nothing selected</button>
<button id="deletedNodesBtn">
Deleted by merging: none
</button>
<input
    id="findGeneLabelInput"
    type="text"
    placeholder="gene label"
    style="width:120px;"
>
<button onclick="findGeneTreeNodesByLabel()">
    🔍 Find label in gene tree
</button>
<button onclick="copySelectedSubtrees()">
    📋 Copy subtree(s)
</button>

<button onclick="pasteCopiedSubtrees()">
    📄 Paste copied subtree(s)
</button>
<button onclick="stripImageFromSelectedNodes()">
    🖼 Strip image
</button>
<button class="mode-btn" data-mode="copy" onclick="setMode('copy')">
📋 Click object to copy
</button>
<script>
document.getElementById("deletedNodesBtn").addEventListener("click",
    async function () {const text = this.textContent;
        try {await navigator.clipboard.writeText(text);alert("Copied to clipboard");
        } catch (err) {console.error(err);alert("Copy failed");}}
);
</script>
        </div>

        """
        
        
        # --- VERY IMPORTANT: expose nodes ---
        html = html.replace(
"var network = new vis.Network(container, data, options);",

"var network = new vis.Network(container, data, options);\n"
"// ======================;\n"
"// EDGE UPDATE TRACER;\n"
"// ======================;\n"

"const edgesDS = network.body.data.edges;const originalEdgeUpdate = edgesDS.update.bind(edgesDS);edgesDS.update = function(item){console.log('EDGE UPDATE CALLED',JSON.parse(JSON.stringify(item)));return originalEdgeUpdate(item);};\n"
"window.network = network;\n"

"// ======================\n"
"// DRAG SAVE (persist positions)\n"
"// ======================\n"
"network.on('dragEnd', function () {\n"
"    const positions = network.getPositions();\n"
"    localStorage.setItem('nodePositions', JSON.stringify(positions));\n"
"});\n"

"// ======================\n"
"// RESTORE NODE POSITIONS (ROBUST FIX)\n"
"// ======================\n"
"network.once('afterDrawing', function () {\n"
"    const saved = localStorage.getItem('nodePositions');\n"
"    if (!saved) return;\n"

"    const positions = JSON.parse(saved);\n"
"    if (!network.body || !network.body.data || !network.body.data.nodes) return;\n"

"    // apply saved positions\n"
"    const updates = Object.keys(positions).map(id => ({\n"
"        id: id,\n"
"        x: positions[id].x,\n"
"        y: positions[id].y\n"
"    }));\n"

"    network.body.data.nodes.update(updates);\n"

"    // force redraw AFTER update\n"
"    network.redraw();\n"

"});\n"

"// ======================\n"
"// INTERACTION CONTROL\n"
"// ======================\n"
"network.on('dragEnd', function () {\n"
"    network.setOptions({ interaction: { dragView: true, dragNodes: true, zoomView: true } });\n"
"});\n"
)



        
        # --- Insert buttons into page ---
        html = html.replace("<body>", "<body>" + custom_controls)
        
        if from_scratch is not None:
        
            with open(from_scratch, encoding="utf-8") as f:
                graph_json = f.read()
        
            html = html.replace(
                "</body>",
        f"""
<script>

window.addEventListener("load", function() {{

    const data =
        {graph_json};

    const nodesDS =
        network.body.data.nodes;

    const edgesDS =
        network.body.data.edges;
    objects = data.objects || [];

    nodesDS.update(data.nodes || []);
    edgesDS.update(data.edges || []);
    collapseGenePassthroughNodes();//if chain of 1 word
    network.redraw();

    // restore camera
    if (
        data.viewPosition &&
        data.scale
    ) {{

        setTimeout(function () {{

            network.moveTo({{

                position:
                    data.viewPosition,

                scale:
                    data.scale,

                animation: false

            }});

        }}, 100);
    }}

    console.log(
        "Loaded from embedded JSON"
    );

}});

</script>
</body>
"""
    )
        
        # --- Write back ---
        with open(html_file, "w", encoding="utf-8") as f:
            f.write(html)
        
        # --- Display ---
        display(IFrame(src=html_file, width="100%", height="900px"))
        
        if save:print(f"Saved lineage-only tree to {html_file}")

    draw_lineage_only(lineage_tree, html_file=o5_dir_path+"/"+filename2,save=1,redraw_all_species_reports=redraw_all_species_reports)
    return