def draw_graph_stretchable3(node_html_dict,gene_tree,filename,interactivity,duplication_events,even_shorter,add_synteny_names,
               MARK_SYNTENY_LARGE,o5_dir_path,with_LCA,do_not_display_here,alignment_file,lineage_tree,filename2,filename3,offset=30*30,
                                          lineage_coord_scale=1.0,all_fonts_scale=1.0,debug_o6=False,island_reports=False):
    from IPython.display import display, HTML
    import re
    import networkx as nx
    import os

    import pandas as pd

    try:report_df = pd.read_excel("islands_reports.xlsx")
    except:report_df=pd.DataFrame()

    # Update gene_tree nodes
    for node, attrs in gene_tree.nodes(data=True):
        # Check if the node has 'start_of_single_species' attribute
        if 'start_of_single_species' in attrs:
            # Add a new attribute 'taxon' with the same value
            gene_tree.nodes[node]['taxon'] = attrs['start_of_single_species']

    """
    if lineage_tree:
        display(list(lineage_tree.nodes()))
        #for node, attrs in gene_tree.nodes(data=True):
        for node, attrs in lineage_tree.nodes(data=True):
            print(node, attrs)
    """
    
    from pyvis.network import Network
    import networkx as nx
        
    def display_and_save_tree_html(gene_tree, html_file="tree.html"):
        import networkx as nx
        from pyvis.network import Network
        from IPython.display import IFrame, display
    
        # -------------------------------------------------
        # 1️⃣ Compute manual tree layout (LEFT → RIGHT)
        # -------------------------------------------------
        def compute_positions(tree, x_scale=1500, y_spacing=120):
    
            roots = [n for n, d in tree.in_degree() if d == 0]
            if not roots:
                raise ValueError("Tree has no root")
            root = roots[0]
    
            pos_x = {}
    
            def dfs_x(node, cumulative=0):
                pos_x[node] = cumulative
                for child in tree.successors(node):
                    length = tree.edges[node, child].get("length", 1.0)
                    dfs_x(child, cumulative + length)
    
            dfs_x(root)
    
            leaves = [n for n in tree.nodes() if tree.out_degree(n) == 0]
            leaves.sort()
    
            pos_y = {leaf: i * y_spacing for i, leaf in enumerate(leaves)}
    
            def assign_y(node):
                children = list(tree.successors(node))
                if not children:
                    return pos_y[node]
                y = sum(assign_y(c) for c in children) / len(children)
                pos_y[node] = y
                return y
    
            assign_y(root)
    
            max_x = max(pos_x.values()) if pos_x else 1

            print("-------------------------------------------------------------")
    
            positions = {}
            for n in tree.nodes():
                x = (pos_x[n] / max_x) * x_scale if max_x > 0 else 0
                y = pos_y[n]
                positions[n] = (x, y)
    
            return positions
    
        positions = compute_positions(gene_tree)
    
        # -------------------------------------------------
        # 2️⃣ Build PyVis network
        # -------------------------------------------------
        net = Network(
            height="900px",
            width="100%",
            directed=True,
            notebook=False,
            cdn_resources="in_line"
        )
    
        # -------------------------------------------------
        # 3️⃣ Add nodes (SAFE LABELS)
        # -------------------------------------------------
        for node, attrs in gene_tree.nodes(data=True):
    
            label = attrs.get("label") or attrs.get("taxon") or str(node)
    
            # 🔥 FORCE visible label (no transparency bugs)
            net.add_node(
                node,
                title=str(node)+"\n"+"{"+',\n'.join(str(key)+":"+str(value) for key,value in dict(attrs).items())+"}",
                label=str(label),
                shape="box",
                x=positions[node][0],
                y=positions[node][1],
                physics=False,
                font={"size": 18, "color": "black"},
                color={
                    "background": "#8ec0fc",
                    "border": "#5a8cc9"
                }
            )
    
        # -------------------------------------------------
        # 4️⃣ Add edges
        # -------------------------------------------------
        for u, v, data in gene_tree.edges(data=True):
            net.add_edge(
                u, v,
                width=2,
                color="black",
                arrows=""
            )
    
        # -------------------------------------------------
        # 5️⃣ Enable zoom + navigation (IMPORTANT)
        # -------------------------------------------------
        options = {
            "physics": {"enabled": False},
            "edges": {
                "smooth": False   # 🔥 THIS is the key line
            },
            "interaction": {
                "dragNodes": True,
                "dragView": True,
                "zoomView": True,
                "navigationButtons": True
            },
            "layout": {"hierarchical": False}
        }
    
        net.options = options
    
        # -------------------------------------------------
        # 6️⃣ Save HTML
        # -------------------------------------------------
        # 6️⃣ Generate HTML
        # -------------------------------------------------
        html = net.generate_html()
        
        # -------------------------------------------------
        # 7️⃣ Inject stretch controls
        # -------------------------------------------------
        custom_controls = """
        <script type="text/javascript">
        
        function stretchX(factor) {
            var updated = nodes.get();
            updated.forEach(function(n) {
                n.x *= factor;
            });
            nodes.update(updated);
        }
        
        function stretchY(factor) {
            var updated = nodes.get();
            updated.forEach(function(n) {
                n.y *= factor;
            });
            nodes.update(updated);
        }
        
        </script>
        
        <div style="margin:10px;">
            <button onclick="stretchX(1.2)">Stretch X</button>
            <button onclick="stretchX(0.8)">Compress X</button>
            <button onclick="stretchY(1.2)">Stretch Y</button>
            <button onclick="stretchY(0.8)">Compress Y</button>
        </div>
        """
        
        # inject right after <body>
        html = html.replace("<body>", "<body>" + custom_controls)
        
        # -------------------------------------------------
        # 8️⃣ Save HTML
        # -------------------------------------------------
        with open(html_file, "w", encoding="utf-8") as f:
            f.write(html)
        
        # -------------------------------------------------
        # 9️⃣ Display in Jupyter
        # -------------------------------------------------
        from IPython.display import IFrame
        display(IFrame(src=html_file, width="100%", height="900px"))
    
        print(f"✅ Saved to {html_file}")

    if gene_tree:
        #display(list(gene_tree.nodes()))
        #for node, attrs in gene_tree.nodes(data=True):
        for node, attrs in gene_tree.nodes(data=True):
            
            print("predecessor:",list(gene_tree.predecessors(node)))
            print(node, attrs)
            print("children   :",list(gene_tree.successors(node)))
            print()

        

        
        display_and_save_tree_html(gene_tree, "phase1_original_tree.html")


        





        
        import networkx as nx
        
        def extract_species(label):
            return label.split("__")[0].replace("_", " ")
        
        def insert_species_nodes_ordered(gene_tree):
            # Step 0: find all nodes to skip (nodes that are under start_of_single_species)
            skip_nodes = set()
            for node, attrs in gene_tree.nodes(data=True):
                if 'start_of_single_species' in attrs:
                    # add the node itself
                    skip_nodes.add(node)
                    # add all descendants of this node
                    skip_nodes.update(nx.descendants(gene_tree, node))
        
            new_nodes = []
            new_edges = []
        
            for node in list(gene_tree.nodes()):
                if node in skip_nodes:
                    continue  # skip nodes in single-species subtrees
        
                attrs = gene_tree.nodes[node]
                successors = list(gene_tree.successors(node))
        
                # only process leaf nodes with label
                if not successors and 'label' in attrs:
                    species = attrs['label'].split("__")[0].replace("_", " ")
                    parents = list(gene_tree.predecessors(node))
        
                    for parent in parents:
                        parent_attrs = gene_tree.nodes[parent]
                        parent_species = parent_attrs.get('taxon', None)
        
                        if parent_species != species:
                            # new node ID as parent_00000_child
                            new_node_id = f"{parent}_00000_{node}"
        
                            # lineage
                            parent_lineage = parent_attrs.get('lineage', []).copy()
                            lineage = parent_lineage + [species]
        
                            new_nodes.append((new_node_id, {'taxon': species, 'lineage': lineage}))
        
                            # rewire edges: parent -> new_node -> leaf
                            new_edges.append((parent, new_node_id))
                            new_edges.append((new_node_id, node))
                            new_edges.append(('REMOVE', (parent, node)))
        
            # Apply new nodes in topological order (after their parent)
            for parent in list(gene_tree.nodes()):
                for n_id, n_attr in new_nodes:
                    if n_id.startswith(f"{parent}_00000_"):
                        gene_tree.add_node(n_id, **n_attr)
        
            # Apply edges
            for edge in new_edges:
                if edge[0] == 'REMOVE':
                    gene_tree.remove_edge(*edge[1])
                else:
                    gene_tree.add_edge(*edge)        

        print("first modification of gene_tree")
        insert_species_nodes_ordered(gene_tree)


        

        



        import networkx as nx
        
        import networkx as nx
        
        def insert_pass_through_nodes_by_taxon_chains_debug(gene_tree):
            """
            For each parent-child edge where both have 'taxon',
            insert intermediate nodes representing the longest possible
            sequence of taxa observed elsewhere between parent_taxon and child_taxon,
            preserving order according to child's lineage, or a fallback lineage.
            """
            import networkx as nx
        
            # Step 0: skip descendants of single-species start nodes
            skip_nodes = set()
            for node, attrs in gene_tree.nodes(data=True):
                if 'start_of_single_species' in attrs:
                    skip_nodes.update(nx.descendants(gene_tree, node))
        
            # Step 1: gather nodes with taxa and all lineages
            taxa_nodes = {attrs['taxon']: node for node, attrs in gene_tree.nodes(data=True) if 'taxon' in attrs}
            all_lineages = [attrs.get('lineage', []) for _, attrs in gene_tree.nodes(data=True) if 'lineage' in attrs]
        
            # Step 2: iterate over parent-child edges
            for parent, child in list(gene_tree.edges()):
                if parent in skip_nodes or child in skip_nodes:
                    continue
        
                parent_taxon = gene_tree.nodes[parent].get('taxon')
                child_taxon = gene_tree.nodes[child].get('taxon')
        
                if not parent_taxon or not child_taxon:
                    continue  # nothing to do
        
                # Step 2a: gather all intermediate taxa observed between parent_taxon and child_taxon
                all_intermediates = set()
                for lin in all_lineages:
                    if parent_taxon in lin and child_taxon in lin:
                        p_idx = lin.index(parent_taxon)
                        c_idx = lin.index(child_taxon)
                        if p_idx < c_idx - 1:
                            intermediates = lin[p_idx + 1:c_idx]
                            # Keep only taxa existing in the tree
                            intermediates = [t for t in intermediates if t in taxa_nodes and t != parent_taxon and t != child_taxon]
                            all_intermediates.update(intermediates)
        
                if not all_intermediates:
                    continue
        
                # Step 2b: determine order
                child_lineage = gene_tree.nodes[child].get('lineage', [])
                if not child_lineage:
                    # fallback: pick any lineage ending with child_taxon
                    fallback_lineages = [lin for lin in all_lineages if lin and lin[-1] == child_taxon]
                    if fallback_lineages:
                        child_lineage = fallback_lineages[0]  # take the first as order hint
        
                ordered_chain = [t for t in child_lineage if t in all_intermediates]
        
                # Step 2c: detect missing intermediates
                missing = all_intermediates - set(ordered_chain)
                if missing:
                    print("missing", missing)
                    ordered_chain.extend(missing)  # append in arbitrary order
        
                if ordered_chain:
                    # Remove the direct edge parent->child
                    if gene_tree.has_edge(parent, child):
                        gene_tree.remove_edge(parent, child)
        
                    last_node_id = parent
                    for t in ordered_chain:
                        # New node ID using parent's id + taxon + child's id
                        new_node_id = f"{last_node_id}____{t}____{child}"
                        # Lineage slice: up to taxon word in child lineage (if exists)
                        if t in child_lineage:
                            idx = child_lineage.index(t) + 1
                            new_lineage = child_lineage[:idx]
                        else:
                            new_lineage = child_lineage
                        gene_tree.add_node(new_node_id, taxon=t, lineage=new_lineage)
                        gene_tree.add_edge(last_node_id, new_node_id)
                        last_node_id = new_node_id
        
                    # Connect last inserted node to original child
                    gene_tree.add_edge(last_node_id, child)



                        
        for node, attrs in gene_tree.nodes(data=True):
            
            print("predecessor:",list(gene_tree.predecessors(node)))
            print(node, attrs)
            print("children   :",list(gene_tree.successors(node)))
            print()

        
        # Phase 2: after inserting species nodes
        display_and_save_tree_html(gene_tree, "phase2_species_nodes.html")

        

        # Phase 3: after restoring pass-through nodes
        print("second modification")
        insert_pass_through_nodes_by_taxon_chains_debug(gene_tree)
        display_and_save_tree_html(gene_tree, "phase3_pass_through_nodes.html")

        for node, attrs in gene_tree.nodes(data=True):
            
            print("predecessor:",list(gene_tree.predecessors(node)))
            print(node, attrs)
            print("children   :",list(gene_tree.successors(node)))
            print()        




        print("lineage")
        for node, attrs in lineage_tree.nodes(data=True):
            
            print("predecessor:",list(lineage_tree.predecessors(node)))
            print(node, attrs)
            print("children   :",list(lineage_tree.successors(node)))
            print()  

        print("making now the lineage html plot")

        
        def draw_lineage_only(lineage_tree, html_file="tree.html"):
            from pyvis.network import Network
            from IPython.display import display, IFrame
        
            # ----------------------------
            # 1️⃣ Compute lineage positions
            # ----------------------------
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
        
            positions = compute_lineage_positions(lineage_tree)
        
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
        
            # ----------------------------
            # 3️⃣ Add nodes
            # ----------------------------
            for node in lineage_tree.nodes():
                x, y = positions[node]
        
                net.add_node(
                    node,
                    label=str(node),
                    shape="box",
                    x=x,
                    y=y,
                    fixed=False
                )
        
            # ----------------------------
            # 4️⃣ Add edges (STRAIGHT)
            # ----------------------------
            for u, v in lineage_tree.edges():
                net.add_edge(u, v)
        
            # ----------------------------
            # 5️⃣ Options (important)
            # ----------------------------
            net.set_options("""
            {
              "physics": { "enabled": false },
              "edges": {
                "smooth": false,
                "arrows": { "to": { "enabled": true } }
              },
              "layout": { "hierarchical": false }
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
            custom_controls = """
            <script type="text/javascript">
            
            function stretchX(factor) {
                var updated = nodes.get();
                updated.forEach(function(n) {
                    n.x *= factor;
                });
                nodes.update(updated);
            }
            
            function stretchY(factor) {
                var updated = nodes.get();
                updated.forEach(function(n) {
                    n.y *= factor;
                });
                nodes.update(updated);
            }
            
            </script>
            
            <div style="margin:10px;">
                <button onclick="stretchX(1.2)">Stretch X</button>
                <button onclick="stretchX(0.8)">Compress X</button>
                <button onclick="stretchY(1.2)">Stretch Y</button>
                <button onclick="stretchY(0.8)">Compress Y</button>
            </div>
            """
            
            # --- VERY IMPORTANT: expose nodes ---
            html = html.replace(
                "var network = new vis.Network(container, data, options);",
                "var network = new vis.Network(container, data, options);\nvar nodes = network.body.data.nodes;"
            )
            
            # --- Insert buttons into page ---
            html = html.replace("<body>", "<body>" + custom_controls)
            
            # --- Write back ---
            with open(html_file, "w", encoding="utf-8") as f:
                f.write(html)
            
            # --- Display ---
            display(IFrame(src=html_file, width="100%", height="900px"))
            
            print(f"Saved lineage-only tree to {html_file}")


        print("before the third transformation")
        draw_lineage_only(lineage_tree, html_file="phase_4_background_lineage.html")
    
    
            
     
    return
    1/0

    def compute_lineage_positions(tree, x_spacing=300, y_spacing=120):
        """
        Compute deterministic tree layout for a lineage tree.
    
        - X = depth in tree
        - Leaves stacked vertically
        - Internal nodes placed at midpoint of their children
        """
    
        # find root
        roots = [n for n, d in tree.in_degree() if d == 0]
        if not roots:
            raise ValueError("Tree has no root")
        root = roots[0]
    
        # compute depth (X coordinate)
        depth = {}
    
        def dfs_depth(node, d=0):
            depth[node] = d
            for child in sorted(tree.successors(node)):
                dfs_depth(child, d+1)
    
        dfs_depth(root)
    
        # assign Y positions
        pos_y = {}
        leaf_index = 0
    
        def assign_y(node):
            nonlocal leaf_index
    
            children = sorted(tree.successors(node))
    
            # leaf
            if not children:
                y = leaf_index * y_spacing
                pos_y[node] = y
                leaf_index += 1
                return y
    
            # internal node
            child_ys = [assign_y(c) for c in children]
    
            # midpoint between first and last child
            y = (child_ys[0] + child_ys[-1]) / 2
            pos_y[node] = y
            return y
            
    
        assign_y(root)
    
        # combine X and Y
        positions = {}
        for node in tree.nodes():
            positions[node] = (depth[node] * x_spacing, pos_y[node])
    
        return positions

    lineage_positions = None

    
    if lineage_tree:
        print("there is lineage tree")
        lineage_positions = compute_lineage_positions(lineage_tree)
    else:print("there is no lineage tree")

    #print("node_html_dict")
    #print(node_html_dict)

    from Bio import SeqIO
    import json
    import re
    
    alignment_dict = {re.sub(r"[,\.\-:() ]", "_", r.id): str(r.seq) for r in SeqIO.parse(alignment_file, "fasta")}
    alignment_json = "var alignmentData = " + json.dumps(alignment_dict) + ";"

    #print("alignment_dict")
    #print(alignment_dict)
    

    from pyvis.network import Network
    from IPython.display import display, HTML

    # -------------------------------------------------
    # 1️⃣ Compute manual phylogenetic layout
    # -------------------------------------------------
    def compute_positions(tree, x_scale=1200, y_spacing=180):

        # find root (node with no parent)
        roots = [n for n, d in tree.in_degree() if d == 0]
        if not roots:
            raise ValueError("Tree has no root (in_degree == 0)")
        root = roots[0]

        pos_x = {}

        # cumulative branch length → horizontal position
        def dfs_x(node, cumulative=0):
            pos_x[node] = cumulative
            for child in tree.successors(node):
                length = tree.edges[node, child].get("length", 0.1)
                dfs_x(child, cumulative + length)

        dfs_x(root)

        # leaves spaced vertically
        leaves = [n for n in tree.nodes() if tree.out_degree(n) == 0]
        leaves.sort()
        pos_y = {leaf: i * y_spacing for i, leaf in enumerate(leaves)}

        # internal nodes centered between children
        def assign_y(node):
            children = sorted(tree.successors(node))
            if not children:
                return pos_y[node]
            y = sum(assign_y(c) for c in children) / len(children)
            pos_y[node] = y
            return y

        assign_y(root)

        # scale X proportionally
        max_x = max(pos_x.values())
        positions = {}
        for n in tree.nodes():
            scaled_x = (pos_x[n] / max_x) * x_scale if max_x > 0 else 0
            positions[n] = (scaled_x, pos_y[n])

        return positions




        

    def compute_positions2_5(tree, lineage_positions, x_scale=200, x_step=120, gene_spacing=30):


        #first no look at lineage_positions and its nodes having names of taxa, but only gathering all first occurences of every taxa across the gene_tree


        #####################################################################
        #debug to tell if step 1 will work
        for node, attrs in tree.nodes(data=True):

            if debug_o6:
                print(f"Node: {node}")
                print("  Attributes:", attrs)
                print("  Successors:", list(tree.successors(node)))
                print("  Predecessors:", list(tree.predecessors(node)))
                print()
            
        
        ###################################################################################################
        # ---------- Step 1: Get first-occurrence leaves per taxon ----------#                            #
        from collections import defaultdict                                                               #
                                                                                                          #
        # Dictionary of lists                                                                             #
        first_occurrences = defaultdict(list)                                                             #
                                                                                                          #
        for node, attrs in gene_tree.nodes(data=True):                                                    #
            lineage = attrs.get("lineage", [])                                                            #
            if not lineage:                                                                               #
                continue                                                                                  #
                                                                                                          #
            # For each taxon in the node's lineage                                                        #
            for taxon in lineage:                                                                         #
                # Check parents: does any parent have this taxon in their lineage?                        #
                parents = list(gene_tree.predecessors(node))                                              #
                parent_has_taxon = any(taxon in gene_tree.nodes[p].get("lineage", []) for p in parents)   #
                                                                                                          #
                if not parent_has_taxon:                                                                  #
                    # Append node to the list of first occurrences for this taxon                         #
                    first_occurrences[taxon].append(node)                                                 #
                                                                                                          #
        # Convert defaultdict to regular dict for readability                                             #
        first_occurrences = dict(first_occurrences)                                                       #
                                                                                                          #
        # Example print                                                                                   #
        if debug_o6:print(first_occurrences)                                                              #
                                                                                                          #
        ###################################################################################################
        
        
    
        # ---------- ROOT ----------
        roots = [n for n, d in tree.in_degree() if d == 0]
        if not roots:
            return {}
    
        root = roots[0]
    
        pos_x = {}
    
        # ---------- X COORDINATES ----------
        def dfs_x(node, x=0):
    
            pos_x[node] = x
    
            for child in tree.successors(node):
    
                is_leaf = tree.out_degree(child) == 0
    
                if is_leaf:
                    length = tree.edges[node, child].get("length", 0.1)
                    dx = length * x_scale
                else:
                    dx = x_step
    
                dfs_x(child, x + dx)
    
        dfs_x(root)
    
        # ---------- GROUP LEAVES BY SPECIES ----------
        species_groups = {}
    
        for n, data in tree.nodes(data=True):
    
            if tree.out_degree(n) == 0:
    
                species = data.get("taxon")
    
                species_groups.setdefault(species, []).append(n)


        
    
        # ---------- Y FOR LEAVES ----------
        pos_y = {}
    
        for species, leaves in species_groups.items():
    
            if species in lineage_positions:
                base_y = lineage_positions[species][1]
            else:
                base_y = 0
    
            k = len(leaves)
    
            for i, leaf in enumerate(sorted(leaves)):
    
                if k == 1:
                    pos_y[leaf] = base_y
                else:
                    offset = (i - (k - 1) / 2) * gene_spacing
                    pos_y[leaf] = base_y + offset
    
        # ---------- INTERNAL NODE Y ----------
        def assign_internal_y(node):
    
            if node in pos_y:
                return pos_y[node]
    
            children = list(tree.successors(node))
    
            child_ys = [assign_internal_y(c) for c in children]
    
            y = (min(child_ys) + max(child_ys)) / 2
    
            pos_y[node] = y
    
            return y
    
        assign_internal_y(root)
    
        # ---------- COMBINE ----------
        positions = {}
    
        for n in tree.nodes():
            positions[n] = (pos_x.get(n, 0), pos_y.get(n, 0))
    
        return positions






    def compute_positions3(tree, lineage_positions, x_scale=200, x_step=120, gene_spacing=30,offset=offset,lineage_coord_scale=lineage_coord_scale):
        import math
        import networkx as nx
        from collections import defaultdict

        #first no look at lineage_positions and its nodes having names of taxa, but only gathering all first occurences of every taxa across the gene_tree


        #####################################################################
        #debug to tell if step 1 will work
        for node, attrs in tree.nodes(data=True):
            if debug_o6:
                print(f"Node: {node}")
                print("  Attributes:", attrs)
                print("  Successors:", list(tree.successors(node)))
                print("  Predecessors:", list(tree.predecessors(node)))
                print()
            
        
        ###################################################################################################
        # ---------- Step 1: Get first-occurrence leaves per taxon ----------#                            #
        from collections import defaultdict                                                               #
                                                                                                          #
        # Dictionary of lists                                                                             #
        first_occurrences = defaultdict(list)                                                             #
                                                                                                          #
        for node, attrs in gene_tree.nodes(data=True):                                                    #
            lineage = attrs.get("lineage", [])                                                            #
            if not lineage:                                                                               #
                continue                                                                                  #
                                                                                                          #
            # For each taxon in the node's lineage                                                        #
            for taxon in lineage:                                                                         #
                # Check parents: does any parent have this taxon in their lineage?                        #
                parents = list(gene_tree.predecessors(node))                                              #
                parent_has_taxon = any(taxon in gene_tree.nodes[p].get("lineage", []) for p in parents)   #
                                                                                                          #
                if not parent_has_taxon:                                                                  #
                    # Append node to the list of first occurrences for this taxon                         #
                    first_occurrences[taxon].append(node)                                                 #
                                                                                                          #
        # Convert defaultdict to regular dict for readability                                             #
        first_occurrences = dict(first_occurrences)                                                       #
                                                                                                          #
        # Example print                                                                                   #
        if debug_o6:print("First occurrences:", first_occurrences)                                        #
                                                                                                          #
        ###################################################################################################
        
        
    
        # ---------- ROOT ----------
        roots = [n for n, d in tree.in_degree() if d == 0]
        if not roots:
            return {}
    
        root = roots[0]
    
        pos_x = {}
    
        # ---------- X COORDINATES ----------
        def dfs_x(node, x=0):
    
            pos_x[node] = x
    
            for child in tree.successors(node):
    
                is_leaf = tree.out_degree(child) == 0
    
                if is_leaf:
                    length = tree.edges[node, child].get("length", 0.1)
                    dx = length * x_scale
                else:
                    dx = x_step
    
                dfs_x(child, x + dx)
    
        dfs_x(root)
    
        # ---------- GROUP LEAVES BY SPECIES ----------
        species_groups = {}
    
        for n, data in tree.nodes(data=True):
    
            if tree.out_degree(n) == 0:
    
                species = data.get("taxon")
    
                species_groups.setdefault(species, []).append(n)


        
    
        # ---------- Y FOR LEAVES ----------
        pos_y = {}

        print("species_groups")
        print(species_groups)
    
        for species, leaves in species_groups.items():

            
    
            if species in lineage_positions:
                base_y = lineage_positions[species][1]
            else:
                base_y = 0
    
            k = len(leaves)
    
            for i, leaf in enumerate(sorted(leaves)):
    
                if k == 1:
                    pos_y[leaf] = base_y
                else:
                    offset = (i - (k - 1) / 2) * gene_spacing
                    pos_y[leaf] = base_y + offset
    
        # ---------- INTERNAL NODE Y ----------
        def assign_internal_y(node):
    
            if node in pos_y:
                return pos_y[node]
    
            children = list(tree.successors(node))
    
            child_ys = [assign_internal_y(c) for c in children]
    
            y = (min(child_ys) + max(child_ys)) / 2
    
            pos_y[node] = y
    
            return y
    
        assign_internal_y(root)
    
        # ---------- COMBINE ----------
        positions = {}
    
        for n in tree.nodes():
            positions[n] = (pos_x.get(n, 0), pos_y.get(n, 0))


        import math


        
        
        # Small debug step: distances of first-occurrences to target lineage_positions
        for taxon, nodes in first_occurrences.items():
            if taxon not in lineage_positions:
                continue
        
            target_x, target_y = lineage_positions[taxon]#background tree
            target_x *= lineage_coord_scale
            target_y *= lineage_coord_scale
        
            if debug_o6:print(f"\nTaxon: {taxon}, target position: ({target_x}, {target_y})")
        
            for node in nodes:
                node_x, node_y = positions[node]#main tree
                distance = math.dist((node_x, node_y), (target_x, target_y))
                if debug_o6:print(f"  Node {node} at ({node_x:.1f}, {node_y:.1f}) -> distance = {distance:.1f}")


        # Small debug: show which nodes of first_occurrences will be aligned to lineage_positions
        for taxon, nodes in first_occurrences.items():
            if taxon not in lineage_positions:
                continue
        
            target_x, target_y = lineage_positions[taxon]
            target_x *= lineage_coord_scale
            target_y *= lineage_coord_scale
            if debug_o6:print(f"\nTaxon: {taxon}, target: ({target_x}, {target_y})")
            for node in nodes:
                node_x, node_y = positions[node]
                distance = ((node_x - target_x)**2 + (node_y - target_y)**2)**0.5
                if debug_o6:print(f"  Node {node} at ({node_x:.1f}, {node_y:.1f}) -> will move to target, distance = {distance:.1f}")

        original_positions = positions.copy()


        

        if "old"=="new":
             # ---------- Small step: move first-occurrence nodes to lineage_positions ----------
            def move_first_occurrences_with_offsets(first_occurrences, positions, lineage_positions, offset=30):
            
                occupied_positions = {}
                moved_nodes = set()
            
                for taxon, nodes in first_occurrences.items():
                    if taxon not in lineage_positions:
                        continue
            
                    target_x, target_y = lineage_positions[taxon]
                    target_x *= lineage_coord_scale
                    target_y *= lineage_coord_scale
            
                    for node in sorted(nodes):
            
                        new_x, new_y = target_x, target_y
            
                        while (new_x, new_y) in occupied_positions:
                            new_y += offset
            
                        print(f"[MOVE] Node {node} ({taxon}) -> ({new_x}, {new_y})")
            
                        positions[node] = (new_x, new_y)
            
                        occupied_positions[(new_x, new_y)] = node
                        moved_nodes.add(node)
            
                return moved_nodes
    
            moved_nodes = move_first_occurrences_with_offsets(first_occurrences, positions, lineage_positions, offset=offset)
        if "new"=="new":
            
             # ---------- Small step: move first-occurrence nodes to lineage_positions ----------
            def move_first_occurrences_with_offsets(first_occurrences, positions, lineage_positions, tree, offset=30):
            
                occupied_positions = {}
                moved_nodes = set()
            
                for taxon, nodes in first_occurrences.items():
            
                    if taxon not in lineage_positions:
                        continue
            
                    target_x, target_y = lineage_positions[taxon]
                    target_x *= lineage_coord_scale
                    target_y *= lineage_coord_scale
            
                    # NEW: sort nodes by parent Y (this replaces sorted(nodes))
                    nodes_sorted = sorted(
                        nodes,
                        key=lambda n: (
                            positions[list(tree.predecessors(n))[0]][1]
                            if list(tree.predecessors(n)) else 0
                        )
                    )
            
                    k = len(nodes_sorted)
            
                    for i, node in enumerate(nodes_sorted):
            
                        new_x = target_x
                        new_y = target_y + (i - (k-1)/2) * offset
            
                        # keep collision avoidance
                        while (new_x, new_y) in occupied_positions:
                            new_y += offset
            
                        if debug_o6:print(f"[MOVE] Node {node} ({taxon}) -> ({new_x}, {new_y})")
            
                        positions[node] = (new_x, new_y)
            
                        occupied_positions[(new_x, new_y)] = node
                        moved_nodes.add(node)
            
                return moved_nodes

            print("first_occurrences")
            print(first_occurrences)
            print("positions")
            print(positions)
            print("lineage_positions")
            print(lineage_positions)
            print("tree")
            print(tree)
            print("offset")
            print(offset)
            moved_nodes = move_first_occurrences_with_offsets(first_occurrences, positions, lineage_positions,tree, offset=offset)


        if debug_o6:print("\n--- DEBUG: nodes affected by moved ancestors or descendants ---")

        for moved in moved_nodes:
        
            # ---------- Descendants ----------
            for d in nx.descendants(tree, moved):
        
                if d in moved_nodes:
                    continue
        
                if debug_o6:print(f"[SUBTREE WARNING] Node {d} may shift because ancestor {moved} moved")
        
            # ---------- Ancestors ----------
            for a in nx.ancestors(tree, moved):
        
                if a in moved_nodes:
                    continue
        
                if debug_o6:print(f"[UPSTREAM WARNING] Node {a} may shift because descendant {moved} moved")
                        
        

        for moved in moved_nodes:

            old_x, old_y = original_positions[moved]
            new_x, new_y = positions[moved]
        
            dx = new_x - old_x
            dy = new_y - old_y
        
            # move entire subtree
            for d in nx.descendants(tree, moved):
        
                if d in moved_nodes:
                    continue
        
                x, y = positions[d]
                positions[d] = (x + dx, y + dy)
        
                if debug_o6:print(f"[SUBTREE SHIFT] Node {d} shifted by ({dx}, {dy}) because {moved} moved from ({old_x, old_y}) to ({new_x, new_y})")

        # ---------- Step: evenly distribute unmoved nodes between moved siblings ----------
        def redistribute_unmoved_between_moved(tree, positions, moved_nodes, x_step=120, y_spacing=150):
            """
            1) Nodes between moved nodes → interpolate
            2) Dangling nodes → uniform X from parent
            """
        
            from copy import deepcopy
            new_positions = deepcopy(positions)
        
            for node in tree.nodes:
        
                if node in moved_nodes:
                    continue
        
                parents = list(tree.predecessors(node))
                if not parents:
                    continue
        
                parent = parents[0]
                parent_x, parent_y = new_positions[parent]
        
                moved_parent = parent in moved_nodes
                moved_children = [c for c in tree.successors(node) if c in moved_nodes]
        
                # CASE 1 — between moved nodes
                if moved_parent and moved_children:
        
                    end_child = moved_children[0]
                    end_x, end_y = new_positions[end_child]
        
                    mid_x = (parent_x + end_x) / 2
                    mid_y = (parent_y + end_y) / 2
        
                    new_positions[node] = (mid_x, mid_y)
        
                # CASE 2 — dangling nodes
                else:
        
                    siblings = list(tree.successors(parent))
                    idx = siblings.index(node)
                    n = len(siblings)
        
                    new_x = parent_x + x_step
                    new_y = parent_y + (idx - (n-1)/2) * y_spacing
        
                    new_positions[node] = (new_x, new_y)
        
            return new_positions
        
        
        # --- Example usage ---
        positions = redistribute_unmoved_between_moved(tree=tree, positions=positions, moved_nodes=moved_nodes,x_step=120*20, y_spacing=150)#13 between 1,14,21

        def finalize_unmoved_internal_positions(tree, positions, moved_nodes, x_step=120, gene_spacing=30):
            """
            Ensure all unmoved internal children are placed at a normal X distance from their parent.
            Children are stacked along Y around the parent's Y.
            Only affects internal nodes (not leaves/proteins).
            """
            from copy import deepcopy
            new_positions = deepcopy(positions)
        
            for parent in tree.nodes:
                # Get unmoved children that are not leaves
                children = [
                    c for c in tree.successors(parent)
                    if c not in moved_nodes and tree.out_degree(c) > 0
                ]
                if not children:
                    continue
        
                n = len(children)
                parent_x, parent_y = positions[parent]
        
                # Spread children along Y around parent_y, and increment X
                for i, child in enumerate(sorted(children)):
                    new_x = parent_x + x_step  # fixed X offset from parent
                    new_y = parent_y + (i - (n-1)/2) * gene_spacing  # stacked along Y
                    new_positions[child] = (new_x, new_y)
        
            return new_positions

        positions=finalize_unmoved_internal_positions(tree=tree, positions=positions, moved_nodes=moved_nodes, x_step=120*10, gene_spacing=30*10)
       

        def snap_leaves_under_parents(tree, positions, leaf_offset=30):
            """
            Move leaf nodes (proteins) very close under their parent.
            `leaf_offset` is vertical distance below parent.
            """
            from copy import deepcopy
            new_positions = deepcopy(positions)
        
            for node in tree.nodes:
                # Leaf nodes have no successors
                if tree.out_degree(node) == 0:
                    parents = list(tree.predecessors(node))
                    if not parents:
                        continue  # skip root
                    parent = parents[0]  # if multiple parents, take first
                    parent_x, parent_y = positions[parent]
        
                    # Keep same X as parent, place just below
                    new_positions[node] = (parent_x, parent_y + leaf_offset)
        
            return new_positions

        #positions=snap_leaves_under_parents(tree, positions, leaf_offset=30)


        def stack_leaf_nodes(tree, positions, leaf_spacing=40):
            from copy import deepcopy
            new_positions = deepcopy(positions)
        
            for parent in tree.nodes:
                leaves = [c for c in tree.successors(parent) if tree.out_degree(c) == 0]
                if not leaves:
                    continue
        
                parent_x, parent_y = positions[parent]
                n = len(leaves)
        
                for i, leaf in enumerate(sorted(leaves)):
                    new_x = parent_x + 120   # small offset from parent
                    new_y = parent_y + (i - (n-1)/2) * leaf_spacing
                    new_positions[leaf] = (new_x, new_y)
        
            return new_positions


        positions=stack_leaf_nodes(tree, positions, 40*3)
        
        if debug_o6:print("debug of positions of compute_positions3")
        if debug_o6:print(positions)

        #critics and question in the end of function ab out what new step to add for now
        #1.
        #1 Actinopteri and 14 Acipenseroidei were absolutely moved. 13 Actinopteri was not put to be exactly in the middle of them, but was left to hang.
        #2.
        #children of 14 Acipenseroidei : 18 Acipenseroidei and 15 Acipenseroidei were not moved to be at a usual for lineage tree distance, instead they hang far away. Their children (19 and 20 of 18. 16 and 17 of 15), too.
        #children of 6 Lepisosteus oculatus were not moved to be at normal distances, too
        #children of 33 Polypteridae being 37 Polypteridae and 34 Polypteridae are not moved to be at a normal distance

        return positions





        


    positions = compute_positions(gene_tree)

    # -------------------------------------------------
    # 2️⃣ Build PyVis network
    # -------------------------------------------------
    net = Network(
    height="900px",
    width="100%",
    directed=True,
    notebook=False,
    cdn_resources="in_line"
    )

    # Ensure all nodes exist in dictionary
    for n in gene_tree.nodes():
        if n not in node_html_dict:
            node_html_dict[n] = [f"Node {n}"]


    import re
    
    from html.parser import HTMLParser
    
    class SpanConverter(HTMLParser):
        def __init__(self):
            super().__init__()
            self.result = []
            self.stack = []
    
        def handle_starttag(self, tag, attrs):
            if tag.lower() == "span":
                style = dict(attrs).get("style", "").replace(" ", "").lower()
                if "text-decoration:underline" in style:
                    self.result.append("<i>")
                    self.stack.append("i")
                elif "color" in style:
                    self.result.append("<b>")
                    self.stack.append("b")
                else:
                    self.stack.append(None)  # keep span as-is
            else:
                self.result.append(f"<{tag}>")
    
        def handle_endtag(self, tag):
            if tag.lower() == "span":
                if self.stack:
                    t = self.stack.pop()
                    if t:
                        self.result.append(f"</{t}>")
            else:
                self.result.append(f"</{tag}>")
    
        def handle_data(self, data):
            self.result.append(data)
    
    def convert_html_for_pyvis(html_text):
        """
        Converts <span> tags in HTML text to <b> or <i> for PyVis HTML labels.
    
        Rules:
        - <span style="color:...">      → <b>
        - <span style="text-decoration: underline;"> → <i>
        - Properly handles nested spans
        """
        parser = SpanConverter()
        parser.feed(html_text)
        return "".join(parser.result)

    print("gene_tree")
    print(gene_tree)
    print("lineage_positions")
    print(lineage_positions)

    positions2_5 = compute_positions2_5(gene_tree, lineage_positions)
    #print("positions2")
    #print(positions2)
    positions2 = compute_positions3(gene_tree, lineage_positions,offset=30*30)



    #before adding gene_tree, adding a lineage_tree on the background
    ######################################################################################
    # ─── Add lineage tree as black/white background ───
    if lineage_tree and lineage_positions:
        for node in lineage_tree.nodes():
            # prefix to avoid collisions
            bg_id = f"lineage_{node}"
    
            x_pos, y_pos = lineage_positions[node]

            x_pos *= lineage_coord_scale
            y_pos *= lineage_coord_scale
            
            # optional: shift left so background is slightly behind main tree
            x_shift = 0
            x_pos += x_shift


            """
            print("node bg_id")
            print(bg_id)
            print("label")
            print(str(node))
            print(" changed x and y")
            print(x_pos, y_pos)
            """
    
            net.add_node(
                bg_id,
                label=str(node),
                shape="box",
                x=x_pos,
                y=y_pos,
                fixed=True,  # prevents dragging
                font={"color": "white", "size": int(20 * all_fonts_scale), "multi": "html"},
                color={"background": "black", "border": "black"},
                borderWidth=1
            )
    
        # Add edges
        '''
        for u, v, data in lineage_tree.edges(data=True):
            net.add_edge(
                f"lineage_{u}",
                f"lineage_{v}",
                color="black",
                arrows={"to": {"enabled": True}},
                physics=False
            )
        '''
    # ───────────────────────────────────────────────
    #######################


    if debug_o6:
        print("positions2_5")
        print(positions2_5)
        print("lineage_positions")
        print(lineage_positions)

    # Add nodes
    for node,attrs in gene_tree.nodes(data=True):
        #html_text = "<br>".join(node_html_dict[node])
        node_html_dict[node]=[line for line in sum([line.split("\n") for line in node_html_dict[node]],[]) if line.strip() and line.strip()!="{}"]
        html_text = "\n".join(((line) if not "{}" in line else "" for line in node_html_dict[node] if not "{}" in line and not "node now" in line and not "node has" in line and not "applying now" in line))


        correct_label=convert_html_for_pyvis(html_text)

        result_distance,result_taxon,protein="","",""

        protein=""#transparent
        
        def extract_label(text):
            pattern = r"\{'label': '(.*?)'\}"
            match = re.search(pattern, text)
            return match.group(1) if match else ""

        def extract_species_from_label(label):
            if not label:
                return None
            species = label.split("__")[0]
            species = species.replace("_", " ")
            return species

        def get_species_slice_html(species_val, report_df, max_rows=55555):
            if species_val is None:
                return ""
        
            slice_df = report_df[report_df["species"] == species_val]
        
            if slice_df.empty:
                return ""
        
            # limit rows to avoid huge labels
            slice_df = slice_df.head(max_rows)
        
            # convert to compact HTML
            html = slice_df.to_html(index=False)
        
            # make it SMALL
            html = f'<div style="font-size:8px">{html}</div>'
        
            return html
            
        def get_acc_slice(label, accession_dict, report_df):
            """
            Given a node label, finds the accession inside it,
            then returns the corresponding slice of report_df based on seq.
        
            Parameters:
                label (str): full label string from gene_tree leaf
                accession_dict (dict): {accession: [gene_ids]}
                report_df (pd.DataFrame): loaded report dataframe
        
            Returns:
                pd.DataFrame or None
            """
        
            for acc, gene_ids in accession_dict.items():
        
                if acc in label:
                    # ensure ints
                    gene_ids_int = [int(g) for g in gene_ids]
        
                    # Step 1: rows matching gene_ids
                    matching_rows = report_df[report_df["gene_id"].isin(gene_ids_int)]
        
                    if matching_rows.empty:
                        return None
        
                    # Step 2: take seq
                    seq_val = matching_rows.iloc[0]["seq"]
        
                    # Step 3: slice by seq
                    slice_df = report_df[report_df["seq"] == seq_val]
        
                    return slice_df


            
        
        #print("debug 6")
        protein=extract_label(correct_label)

        was_there_any_result_taxon=False
        
        if even_shorter:
            pass
            #print("\"")
            #print(correct_label)
            #print("\"")
            
            match=""
            match = re.search(r'distance[^<]*', correct_label)
            
            result_distance,result_taxon,protein="","",""
            
            if match:
                result_distance = "<i>"+match.group(0)+"</i>"
            
            match=""
            match = re.search(r'<b>(\([^)]*\))</b> (?=within)', correct_label)
            
            
            
            if match:
                result_taxon = match.group(1)
                was_there_any_result_taxon=True
            
            match=""
            
        is_transparent=bool(protein)
        #print(html_text)

        #print("the last look at protein")
        protein=extract_label(correct_label)#for some reason I have to do it again
        #print(protein)
        protein=extract_label(correct_label)#for some reason I have to do it again
        is_transparent=bool(protein)


        base_alpha = 0.075 if is_transparent else 1
        
        part_about_synteny_names=""
        
        
        if add_synteny_names:
            for keee,vaaa in add_synteny_names.items():
                #if protein and (protein in keee or keee in protein):
                if protein and (protein==keee):
                    part_about_synteny_names="\n"+add_synteny_names[keee]


        #adding not transparent large label
        part_about_synteny_names = ""
        has_synteny = False
        
        if add_synteny_names and protein in add_synteny_names:
            part_about_synteny_names = add_synteny_names[protein]
            has_synteny = True
        #adding not transparent large label




        x_pos,y_pos=0,0
        x_pos=positions[node][0]
        y_pos=positions[node][1]
        if lineage_tree and lineage_positions:
            
            x_pos, y_pos = positions2[node]



            
        
        #for node, attrs in gene_tree.nodes(data=True):

        '''
        print("node")
        print(node)
        print("label")
        print(" ".join((str(node),result_taxon ,protein,part_about_synteny_names)) if even_shorter else correct_label,)
        print("taxon")
        print("'"+result_taxon.strip("()")+"'")
        print("was_there_any_result_taxon")
        print(was_there_any_result_taxon)
        print(" preliminary x and y")
        print(positions[node])
        print(" changed x and y")
        print(x_pos, y_pos)
        '''
        
            
        net.add_node(
            node,
            label=" ".join((str(node),result_taxon ,protein,part_about_synteny_names)) if even_shorter else correct_label,
            shape="box",
            taxon="'"+result_taxon.strip("()")+"'",
            was_there_any_result_taxon=was_there_any_result_taxon,
            x=x_pos,
            y=y_pos,
            fixed=False,
            
            protein=protein,
            
            baseAlpha=base_alpha,   # 🔥 important
            font={
    "multi": "html",
    "size": int(28 * all_fonts_scale),
    "color": f"rgba(0,0,0,{base_alpha})"
},
            color={
                "background": f"rgba(142,192,252,{base_alpha})",
                "border": f"rgba(90,140,201,{base_alpha})"
            },
            borderWidth=1
        )

        if has_synteny and MARK_SYNTENY_LARGE:
            annotation_id = f"{node}_synteny"
            offset_x = 0
            offset_y = -10
            net.add_node(
                annotation_id,
                label=part_about_synteny_names,
                shape="box",
                x=x_pos,
                y=y_pos + offset_y,
                physics=False,
                fixed={"x": False, "y": False},
                font={
                    "size": 20*all_fonts_scale,
                    "color": "black"
                },
                color={
                    "background": "white",
                    "border": "black"
                },
                borderWidth=2
            )
            
            net.add_edge(
                node,
                annotation_id,
                color="rgba(0,0,0,0.15)",
                arrows="",
                physics=False,
                length=1
            )
        #adding not transparent large label

    # Add edges
    for u, v, data in gene_tree.edges(data=True):
        length = data.get("length", 0.1)
        net.add_edge(u, v, title=f"length = {length}")

    # Disable physics (we control positions)

 
    # -------------------------------------------------
    # 3️⃣ Generate HTML
    # -------------------------------------------------
    html = net.generate_html()

    # -------------------------------------------------
    # 4️⃣ Inject stretch buttons (custom JS)
    # -------------------------------------------------
    custom_controls = """
    <script type="text/javascript">

    function stretchX(factor) {
        var updated = nodes.get();
        updated.forEach(function(n) {
            n.x *= factor;
        });
        nodes.update(updated);
    }

    function stretchY(factor) {
        var updated = nodes.get();
        updated.forEach(function(n) {
            n.y *= factor;
        });
        nodes.update(updated);
    }

    </script>

    <div style="margin:10px;">
        <button onclick="stretchX(1.2)">Stretch X</button>
        <button onclick="stretchX(0.8)">Compress X</button>
        <button onclick="stretchY(1.2)">Stretch Y</button>
        <button onclick="stretchY(0.8)">Compress Y</button>
    </div>
    """

    

               
    net.set_options("""
    {
      "physics": { "enabled": false },
      "edges": { "smooth": false ,
            "arrows": {
                "to": { "enabled": true }
            }},
      "interaction": {
              "dragNodes": true,
              "dragView": true,
              "zoomView": true,
              "navigationButtons": true
            },
        "layout": {
        "hierarchical": false
      }
    }
    """)


    html = html.replace("<body>", "<body>" + custom_controls)

    # -------------------------------------------------
    # 5️⃣ Save file
    # -------------------------------------------------

    
    html_file=(o5_dir_path+"/")*bool(o5_dir_path)+filename2
    
    try:
        os.makedirs(o5_dir_path, exist_ok=True)
    except OSError as e:
        print(f"Error: {e}")
        
    with open(html_file, "w", encoding="utf-8") as f:
        f.write(html)


    #will draw lineage_tree if filename3 exists


    
    if filename3:
        # ============================
        # Draw lineage_tree
        # ============================

        def compute_positions2(tree, x_spacing=200, y_spacing=120):
            """
            Compute deterministic tree layout.
        
            X = depth of node
            Y = vertical ordering of leaves
            Internal nodes are placed at the midpoint of their children.
            """
        
            positions = {}
        
            # find root (node with no predecessors)
            roots = [n for n in tree.nodes() if tree.in_degree(n) == 0]
            if not roots:
                raise ValueError("Tree has no root")
            root = roots[0]
        
            # assign X positions (depth)
            depths = {}
        
            def assign_depth(node, depth):
                depths[node] = depth
                for child in tree.successors(node):
                    assign_depth(child, depth + 1)
        
            assign_depth(root, 0)
        
            # assign Y positions
            leaf_counter = 0
            y_positions = {}
        
            def assign_y(node):
                nonlocal leaf_counter
        
                children = sorted(tree.successors(node))
        
                # leaf
                if not children:
                    y = leaf_counter * y_spacing
                    leaf_counter += 1
                    y_positions[node] = y
                    return y
        
                # internal node
                child_ys = [assign_y(child) for child in children]
                y = (min(child_ys) + max(child_ys)) / 2
                y_positions[node] = y
                return y
        
            assign_y(root)
        
            # combine X and Y
            for node in tree.nodes():
                x = depths[node] * x_spacing
                y = y_positions[node]
                positions[node] = (x, y)
        
            return positions
        
        if lineage_tree:
            '''
            for node, attrs in lineage_tree.nodes(data=True):
                print(f"Node: {node}")
                print("  Attributes:", attrs)
                print("  Successors:", list(lineage_tree.successors(node)))
                print("  Predecessors:", list(lineage_tree.predecessors(node)))
                print()
            '''
        
            lineage_positions = compute_positions2(lineage_tree)
            lineage_positions = compute_lineage_positions(lineage_tree)
        
            net3 = Network(
                height="900px",
                width="100%",
                directed=True,
                notebook=False,
                cdn_resources="in_line"
            )
        
            for node in lineage_tree.nodes():
                x = lineage_positions[node][0]
                y = lineage_positions[node][1]
        
                net3.add_node(
                    node,
                    label=str(node),
                    shape="box",
                    x=x,
                    y=y,
                    fixed=False
                )
        
            for u, v, data in lineage_tree.edges(data=True):
                length = data.get("length",0.1)
                net3.add_edge(u,v,title=f"length = {length}")
        
            net3.set_options("""
            {
              "physics": { "enabled": false },
              "edges": { "smooth": false,
                         "arrows": { "to": { "enabled": true } } },
              "layout": { "hierarchical": false }
            }
            """)
        
            html3 = net3.generate_html()
        
            html_file3 = (o5_dir_path+"/")*bool(o5_dir_path) + filename3
        
            with open(html_file3,"w",encoding="utf-8") as f:
                f.write(html3)
        
            print(f"Saved lineage tree to {filename3}")

            from IPython.display import IFrame
            display(IFrame(src=html_file3,width="100%",height="900px"))
    #end of filename3
    else:
        #print("no filename3")
        pass

    if interactivity:
        #start of interactivity adding
        
        # Optional: Taxon highlight buttons for duplication_events duplication_events = { "TaxonA": {"events": [1, 2], "non_events": [3, 4]}, "TaxonB": {"events": [5], "non_events": [6, 7]} } 
        
        if "duplication_events" in globals():
            duplication_events={key:val for key,val in duplication_events.items() if len(val[events])}
        taxa = list(duplication_events.keys()) # list of taxon names 
        
        
        
        # --- Optional: Taxon highlight buttons with reset ---
        base_alpha_map = {}
        for node in gene_tree.nodes():
            base_alpha_map[node] = 0.075 if bool(extract_label(convert_html_for_pyvis(
                "\n".join(node_html_dict[node])
            ))) else 1

        import json
        base_alpha_js = "var baseAlphaMap = " + json.dumps(base_alpha_map) + ";"


        import json
        
        base_alpha_map = {}
        for node in gene_tree.nodes():
            base_alpha_map[node] = 0.075 if bool(extract_label(
                convert_html_for_pyvis("\n".join(node_html_dict[node]))
            )) else 1
        
        base_alpha_js = "var baseAlphaMap = " + json.dumps(base_alpha_map) + ";"


        import json

        original_border_map = {}
        
        for node in gene_tree.nodes():
            base_alpha = 0.075 if bool(extract_label(
                convert_html_for_pyvis("\n".join(node_html_dict[node]))
            )) else 1
        
            original_border_map[node] = f"rgba(90,140,201,{base_alpha})"
        
        border_map_js = "var originalBorderMap = " + json.dumps(original_border_map) + ";"

        import json
        
        original_alpha_map = {}
        for node in gene_tree.nodes():
            base_alpha = 0.075 if bool(extract_label(
                convert_html_for_pyvis("\n".join(node_html_dict[node]))
            )) else 1
            original_alpha_map[node] = base_alpha
        
        alpha_map_js = "var originalAlphaMap = " + json.dumps(original_alpha_map) + ";"

        import json

        # Collect only the nodes that are originally transparent
        transparent_nodes_map = {
            node: 0.075 for node in gene_tree.nodes()  # example base alpha for transparent nodes
            if bool(extract_label(convert_html_for_pyvis("\n".join(node_html_dict[node]))))
        }
        
        # Convert to JS
        transparent_nodes_js = "var transparentNodes = " + json.dumps(transparent_nodes_map) + ";"
        """ + border_map_js + alpha_map_js + transparent_nodes_js + """

        if not with_LCA:
            js = """
            <script>
            // Map of nodes that are originally transparent
            var transparentNodes = {};  // {nodeId: originalAlpha}
            """ + border_map_js + alpha_map_js + transparent_nodes_js + """
            var activeTaxon = null;
            
            function resetNodes(){
                var all = window.network.body.data.nodes.get();
            
                all.forEach(function(n){
                    window.network.body.data.nodes.update({
                        id: n.id,
                        borderWidth: 1,
                        color: { border: originalBorderMap[n.id] }
                    });
                });
            }
            
            function highlightTaxon(taxon){
            
                if(activeTaxon === taxon || taxon === null){
                    activeTaxon = null;
                    resetNodes();
                    return;
                }
            
                activeTaxon = taxon;
                resetNodes();
            """
        else:
            js = """
            <script>
            // Map of nodes that are originally transparent
            var transparentNodes = {};  // {nodeId: originalAlpha}
            """ + border_map_js + alpha_map_js + transparent_nodes_js + """
            var activeTaxon = null;
            
            function resetNodes(){
                var all = window.network.body.data.nodes.get();
            
                all.forEach(function(n){
                    window.network.body.data.nodes.update({
                        id: n.id,
                        borderWidth: 1,
                        color: { border: originalBorderMap[n.id] }
                    });
                });
            }"""+\
            """function highlightTaxon(taxon){
            
                resetNodes();
            
                // ---- Build parent map ----
                var parentMap = {};
                window.network.body.data.edges.get().forEach(function(edge){
                    parentMap[edge.to] = edge.from;
                });
            
                function getAncestors(node){
                    var ancestors = [];
                    while(parentMap[node] !== undefined){
                        node = parentMap[node];
                        ancestors.push(node);
                    }
                    return ancestors;
                }
            
                function findLCA(a, b){
                    var ancestorsA = [a].concat(getAncestors(a));
                    var ancestorsB = [b].concat(getAncestors(b));
            
                    for(var i=0; i<ancestorsA.length; i++){
                        if(ancestorsB.includes(ancestorsA[i])){
                            return ancestorsA[i];
                        }
                    }
                    return null;
                }"""
            
        

        
        #older version ↓
        #older version ↑
        #newer version ↓
        #newer version ↑

        #green LCA#

        if with_LCA:
            js +"""
        // ---- Build parent map ----
var parentMap = {};
window.network.body.data.edges.get().forEach(function(edge){
parentMap[edge.to] = edge.from;
});

// ---- Get all ancestors of a node ----
function getAncestors(node){
var ancestors = [];
while(parentMap[node] !== undefined){
node = parentMap[node];
ancestors.push(node);
}
return ancestors;
}

// ---- Find LCA of two nodes ----
function findLCA(a, b){
var ancestorsA = [a].concat(getAncestors(a));
var ancestorsB = [b].concat(getAncestors(b));

for(var i=0; i<ancestorsA.length; i++){
if(ancestorsB.includes(ancestorsA[i])){
return ancestorsA[i];
}
}
return null;
}"""
        #green LCA#

        #not green
        if not with_LCA:
            for taxon, data in duplication_events.items():
                js += f"if(taxon === '{taxon}') {{\n"
            
                for n in [one[-2] for one in data["events"]]:
                    js += f"""
                    window.network.body.data.nodes.update({{
                        id:{n},
                        borderWidth:4,
                        color:{{border:'red'}}
                    }});
                    """
            
                for n in data["non_events"]:
                    js += f"""
                    window.network.body.data.nodes.update({{
                        id:{n},
                        borderWidth:4,
                        color:{{border:'orange'}}
                    }});
                    """
            
                js += "}\n"
            
            js += "}\n</script>\n"
        #not green

        #green LCA
        
        if with_LCA:
            for taxon, data in duplication_events.items():
                js += f"if(taxon === '{taxon}') {{\n"
            
                # Collect all highlighted nodes into one JS array
                highlighted_nodes = [one[-2] for one in data["events"]] + data["non_events"]
                js += "var highlighted = [];\n"
            
                for n in [one[-2] for one in data["events"]]:
                    js += f"""
                    highlighted.push({n});
                    window.network.body.data.nodes.update({{
                        id:{n},
                        borderWidth:4,
                        color:{{border:'red'}}
                    }});
                    """
            
                for n in data["non_events"]:
                    js += f"""
                    highlighted.push({n});
                    window.network.body.data.nodes.update({{
                        id:{n},
                        borderWidth:4,
                        color:{{border:'orange'}}
                    }});
                    """
            
                # ---- Compute LCAs ----
                js += """
                var lcaSet = new Set();
            
                for(var i=0; i<highlighted.length; i++){
                    for(var j=i+1; j<highlighted.length; j++){
                        var lca = findLCA(highlighted[i], highlighted[j]);
                        if(lca !== null){
                            lcaSet.add(lca);
                        }
                    }
                }

                /*
            
                lcaSet.forEach(function(id){
                    window.network.body.data.nodes.update({
                        id:id,
                        borderWidth:4,
                        color:{border:'green'}
                    });
                });
                //only one color
                */

                lcaSet.forEach(function(id){

                var node = window.network.body.data.nodes.get(id);
            
                var borderColor = node.color.border;
            
                // If node already red/orange keep it
                if(borderColor === 'red' || borderColor === 'orange'){
            
                    window.network.body.data.nodes.update({
                        id:id,
                        borderWidth:4,   // inner red/orange border
                        shadow:{
                            enabled:true,
                            color:'green',
                            size:12,     // outer green ring thickness
                            x:0,
                            y:0
                        }
                    });
            
                }else{
            
                    // pure LCA node
                    window.network.body.data.nodes.update({
                        id:id,
                        borderWidth:4,
                        color:{border:'green'}
                    });
            
                }
            
            });
                """
            
                js += "}\n"
            
            js += "}\n</script>\n"
        #green LCA

        #This is O(n²) per taxon click.
        
        #If you have:
        
        #10 highlighted nodes → perfectly fine
        
        #500 highlighted nodes → slow
        
        #If your trees are large, I can optimize it.
        
        #Tell me:
        
        #Should green override red/orange
        #or only apply to nodes that are not already red/orange?

        
        
        
        # --- Buttons HTML ---
        buttons_html = '<button onclick="highlightTaxon(null)">Reset</button> '
        for taxon in duplication_events.keys():
            buttons_html += f'<button onclick="highlightTaxon(\'{taxon}\')">{taxon}</button> '


        clustal_panel_js = f"""
<script>
{alignment_json}

var proteinsInPanel = [];
var panel = null;

function createAlignmentPanel(){{
    console.log("createAlignmentPanel called!");
    if(!panel){{
        panel = document.createElement("div");
        panel.style.position = "absolute";
        panel.style.left = "100px";
        panel.style.top = "100px";
        panel.style.background = "white";
        panel.style.fontSize = "11px";
        panel.style.lineHeight = "9px";
        panel.style.border = "1px solid black";
        panel.style.padding = "10px";
        panel.style.zIndex = 9999;
        panel.style.maxHeight = "80%";
        panel.style.overflowY = "auto";
        panel.style.cursor = "move";
        panel.style.marginBottom = "1px";
        
        document.body.appendChild(panel);
        makeDraggable(panel);
    }}
    panel.innerHTML = "";
    proteinsInPanel.forEach(function(protein){{
        if(!alignmentData[protein]) return;
        var seqDiv = document.createElement("div");
        seqDiv.style.marginBottom = "10px";
        seqDiv.innerHTML = `<b>${{protein}}</b> <button onclick="removeProtein('${{protein}}')">❌</button><pre>${{alignmentData[protein].trimEnd()}}</pre>`;


        
        panel.appendChild(seqDiv);
    }});
}}

function removeProtein(p){{
    proteinsInPanel = proteinsInPanel.filter(x => x !== p);
    createAlignmentPanel();
}}

function makeDraggable(el){{
    let offsetX, offsetY;
    el.onmousedown = function(e){{
        offsetX = e.clientX - el.getBoundingClientRect().left;
        offsetY = e.clientY - el.getBoundingClientRect().top;

        function moveAt(e) {{
            el.style.left = e.pageX - offsetX + "px";
            el.style.top = e.pageY - offsetY + "px";
        }}

        function onMouseMove(e) {{ moveAt(e); }}

        document.addEventListener('mousemove', onMouseMove);
        document.onmouseup = function() {{
            document.removeEventListener('mousemove', onMouseMove);
            document.onmouseup = null;
        }};
    }};
}}

</script>
"""
        
        # --- Insert into PyVis HTML ---
        net.save_graph(html_file)
        
        with open(html_file, "r") as f:
            html_content = f.read()
            
        set_transparency_slider="""
        
        <script type="text/javascript">
        """+base_alpha_js+"""  // <-- inject the Python-generated JS here
        // baseAlphaMap must be defined in Python and inserted as JS variable
        // Example in Python:
        // import json
        // base_alpha_map = {str(n): 0.075 if is_transparent else 1 for n in network.nodes}
        // js_base_alpha = f"var baseAlphaMap = {json.dumps(base_alpha_map)};"
        
        function setTransparency(percent){
            var newAlpha = percent / 100.0;  // absolute alpha
            var nodes = window.network.body.data.nodes.get();
        
            nodes.forEach(function(n){
                var baseAlpha = baseAlphaMap[n.id] || 1;
                // Only change nodes that were originally transparent
                if(baseAlpha < 1){
                    window.network.body.data.nodes.update({
                        id: n.id,
                        color: {
                            background: `rgba(142,192,252,${newAlpha})`,
                            border: `rgba(90,140,201,${newAlpha})`
                        },
                        font: { color: `rgba(0,0,0,${newAlpha})` }
                    });
                }
            });
        
            document.getElementById("transValue").innerText = percent + "%";
        }
        
        // Initialize slider label
        document.getElementById("transValue").innerText = document.getElementById("transparencySlider").value + "%";
        </script>
        
        <div style="margin:15px;">
          <label>
            Transparency:
            <input type="range" min="0" max="100" value="7.5" step="0.1" id="transparencySlider"
                   oninput="setTransparency(this.value)">
            <span id="transValue">7.5%</span>
          </label>
        </div>"""
            
        # Inject stretch buttons
        html_content = html_content.replace("<body>", "<body>" + custom_controls+set_transparency_slider)

        #Insert event and non event buttons
        html_content = html_content.replace("</body>", buttons_html + js + "</body>")

        #from scripts.js_draggable_subtree import js_draggable_subtree


        js_draggable_subtree=''''''
        html_content = html_content.replace("</body>", js_draggable_subtree + "</body>")


        idk="""<script>
window.addEventListener("load", function() {
    if (!window.network) {
        console.error("window.network not ready yet!");
        return;
    }

    // click handler for nodes
    window.network.on("click", function(params) {
        console.log("Click fired!", params);  // debug: check console
        var nodeData = window.network.body.data.nodes.get(nodeId);
        console.log("Node data:", nodeData);
        console.log("AlignmentData keys:", Object.keys(alignmentData));
        console.log("Protein in alignmentData?", alignmentData[protein]);
        if (params.nodes.length === 0) return;

        var nodeId = params.nodes[0];
        var nodeData = window.network.body.data.nodes.get(nodeId);
        var protein = nodeData.protein;

        if (protein && alignmentData[protein] && !proteinsInPanel.includes(protein)) {
            proteinsInPanel.push(protein);
            createAlignmentPanel();
        }
    });
});
</script>"""
        

        html_content = html_content.replace(
            "var network = new vis.Network(container, data, options);",
            "var network = new vis.Network(container, data, options);\nwindow.network = network;"
        )


        html_content = html_content.replace("</body>", clustal_panel_js + idk+ "</body>")

        
        
        with open(html_file, "w") as f:
            f.write(html_content)
        
        print(f"Taxon highlight buttons (with toggle/reset) inserted. Open {html_file} to test.")
        #end of interactivity adding


        

    # -------------------------------------------------
    # 6️⃣ Display in Jupyter
    # -------------------------------------------------
    if interactivity and not do_not_display_here:
        #display(HTML(html_content))
        from IPython.display import IFrame
        display(IFrame(src=html_file, width="100%", height="900px"))
    elif not do_not_display_here:display(HTML(html))


    print(f"Saved to {filename2}")