def draw_graph_stretchable(node_html_dict,gene_tree,filename,interactivity,duplication_events,even_shorter,add_synteny_names,
               MARK_SYNTENY_LARGE,o5_dir_path,with_LCA,do_not_display_here,alignment_file,lineage_tree,filename2,font_multiplier_o5,font_multiplier_o5_2,edge_length_multiplier,three_d_size,type_node_values=0):
    from IPython.display import display, HTML
    import re

    if type_node_values:
        for node, attrs in gene_tree.nodes(data=True):
            print(node, attrs)
    """
    if lineage_tree:
        display(list(lineage_tree.nodes()))
        #for node, attrs in gene_tree.nodes(data=True):
        for node, attrs in lineage_tree.nodes(data=True):
            print(node, attrs)
    """

    #print("node_html_dict")
    #print(node_html_dict)

    from Bio import SeqIO
    import json
    import re
    
    alignment_dict = {re.sub(r"[,\.\-:() ]", "_", r.id): str(r.seq) for r in SeqIO.parse(alignment_file, "fasta")}
    alignment_json = "var alignmentData = " + json.dumps(alignment_dict) + ";"

    #print("alignment_dict")
    #print(alignment_dict)


    #display(list(gene_tree.nodes()))
    #for node, attrs in gene_tree.nodes(data=True):
    #for node, attrs in gene_tree.nodes(data=True):
    #    print(node, attrs)



    ###################################################################################################
    import networkx as nx                                                                             #
    from collections import defaultdict                                                               #
                                                                                                      #
    # Dictionary of lists: first-occurrence nodes per taxon                                           #
    first_occurrences = defaultdict(list)                                                             #
                                                                                                      #
    # Dictionary of sets: nodes we must skip for a given taxon                                        #
    # Once a first-occurrence is found, all its descendants are blocked                               #
    blocked_for_taxon = defaultdict(set)                                                              #
                                                                                                      #
    for node, attrs in gene_tree.nodes(data=True):                                                    #
        lineage = attrs.get("lineage", [])                                                            #
        label = attrs.get("label", "")                                                                #
                                                                                                      #
        # If both lineage and label are empty, skip node                                              #
        if not lineage and not label:                                                                 #
            continue                                                                                  #
                                                                                                      #
        # Collect candidate taxa from lineage + label (protein)                                       #
        candidate_taxa = set(lineage)                                                                 #
                                                                                                      #
        # Extract taxon names from label (replace "_" with " ")                                       #
        if label:                                                                                     #
            parts = label.split("__")                                                                 #
            if parts:                                                                                 #
                protein_taxon = parts[0].replace("_", " ")                                            #
                candidate_taxa.add(protein_taxon)                                                     #
                                                                                                      #
        for taxon in candidate_taxa:                                                                  #
            # Skip node if it is a descendant of a previous first-occurrence                          #
            if node in blocked_for_taxon[taxon]:                                                      #
                continue                                                                              #
                                                                                                      #
            # Check if any parent has this taxon in lineage                                           #
            parents = list(gene_tree.predecessors(node))                                              #
            parent_has_taxon = any(taxon in gene_tree.nodes[p].get("lineage", []) for p in parents)   #
                                                                                                      #
            if not parent_has_taxon:                                                                  #
                # This node is the first occurrence of this taxon                                     #
                first_occurrences[taxon].append(node)                                                 #
                                                                                                      #
                # Mark all descendants as blocked for this taxon                                      #
                descendants = nx.descendants(gene_tree, node)                                         #
                blocked_for_taxon[taxon].update(descendants)                                          #
                                                                                                      #
    # Convert to regular dict for readability                                                         #
    first_occurrences = dict(first_occurrences)                                                       #
                                                                                                      #
    # Example print                                                                                   #
    if 1:                                                                                             #
        print("First occurrences:", first_occurrences)                                                #
                                                                                                      #
    ###################################################################################################

    import json
    first_occ_js = "var firstOccurrences = " + json.dumps(first_occurrences) + ";"

    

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
        pos_y = {leaf: i * y_spacing * edge_length_multiplier for i, leaf in enumerate(leaves)}

        # internal nodes centered between children
        def assign_y(node):
            children = list(tree.successors(node))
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
            scaled_x = (pos_x[n] / max_x) * x_scale* edge_length_multiplier if max_x > 0 else 0
            positions[n] = (scaled_x, pos_y[n])

        return positions


    positions = compute_positions(gene_tree)

    # -------------------------------------------------
    # 2️⃣ Build PyVis network
    # -------------------------------------------------
    net = Network(
        height="900px",
        width="100%",
        directed=True,            # keep True for duplication edges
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
            tag = tag.lower()
            if tag == "span":
                if self.stack:
                    t = self.stack.pop()
                    if t:
                        self.result.append(f"</{t}>")
            else:
                # Only append if it's a known tag you want to allow
                if tag in {"b", "i", "u", "em", "strong", "br"}:  # extend as needed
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
    

    # Add nodes
    for node in gene_tree.nodes():
        #html_text = "<br>".join(node_html_dict[node])
        node_html_dict[node]=[line for line in sum([line.split("\n") for line in node_html_dict[node]],[]) if line.strip() and line.strip()!="{}"]
        html_text = "\n".join(((line) if not "{}" in line else "" for line in node_html_dict[node] if not "{}" in line and not "node now" in line and not "node has" in line and not "applying now" in line))
        
            #print("html_text")
            #print(html_text)
            #1/0
        
        #print("html_text")
        #print(html_text)
        #print("convert_html_for_pyvis(html_text)")
        #print(convert_html_for_pyvis(html_text))




        correct_label=convert_html_for_pyvis(html_text)

        result_distance,result_taxon,protein="","",""

        protein=""#transparent
        
        def extract_label(text):
            pattern = r"\{'label': '(.*?)'\}"
            match = re.search(pattern, text)
            return match.group(1) if match else ""
        
        #print("debug 6")
        protein=extract_label(correct_label)
        #print("correct_label")
        #print(correct_label)
        #print('''                    def extract_label(text):
        #    pattern = r"\{'label': '(.*?)'\}"
        #    match = re.search(pattern, text)
        #    return match.group(1) if match else ""''')
        #print("protein")
        #print(protein)
        #print("is_transparent")
        #print(bool(protein))
        
        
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
            
            match=""
            
        is_transparent=bool(protein)
        #print(html_text)

        #print("the last look at protein")
        protein=extract_label(correct_label)#for some reason I have to do it again
        #print(protein)
        protein=extract_label(correct_label)#for some reason I have to do it again
        is_transparent=bool(protein)

        #older version ↓
        """
        net.add_node(
            node,
            label=" ".join((str(node),result_taxon ,protein)) if even_shorter else correct_label,
            shape="box",
            x=positions[node][0],
            y=positions[node][1],
            fixed=False,
            font={
                "multi":"html",#"multi": True,
                "size": 14,
                "color": "rgba(0,0,0,0.075)" if is_transparent else "rgba(0,0,0,1)"
            },
            color={
                    "background": "rgba(142,192,252,0.075)" if is_transparent
                                  else "rgba(142,192,252,1)",
                    "border": "rgba(90,140,201,0.075)" if is_transparent
                              else "rgba(90,140,201,1)"
                  }
        )
        """
        #older version ↑

        #newer version ↓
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
            
        net.add_node(
            node,
            label=" ".join((str(node),result_taxon ,protein,part_about_synteny_names)) if even_shorter else correct_label,
            shape="box",
            taxon="'"+result_taxon.strip("()")+"'",
            x=positions[node][0],
            y=positions[node][1],
            fixed=False,
            
            protein=protein,
            baseAlpha=base_alpha,   # 🔥 important
            font={
                "multi": "html",
                "size": int(14 * font_multiplier_o5),
                "color": f"rgba(0,0,0,{base_alpha})"
            },
            color={
                "background": f"rgba(142,192,252,{base_alpha})",
                "border": f"rgba(90,140,201,{base_alpha})"
            },
            borderWidth=1
        )
        #newer version ↑

        #adding not transparent large label
        if has_synteny and MARK_SYNTENY_LARGE:

            annotation_id = f"{node}_synteny"
        
            net.add_node(
                annotation_id,
                label=part_about_synteny_names,
                shape="box",
                x=positions[node][0] + 40,   # shift slightly right
                y=positions[node][1] - 40,   # shift slightly up
                physics=False,
                fixed=False,
                font={
                    "size": int(55 * font_multiplier_o5_2),   # 🔥 large font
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
                color="rgba(0,0,0,0.2)",
                arrows=""
            )
        #adding not transparent large label

    """
    # -----------------------------------------
    # Mark shorter vs longer edges for each parent
    # -----------------------------------------
    for parent in gene_tree.nodes():
        children = list(gene_tree.successors(parent))
        if len(children) != 2:
            continue  # only process parents with exactly 2 children
    
        lengths = [gene_tree.edges[parent, child].get("length", 0.1) for child in children]
        shorter_index = lengths.index(min(lengths))
        
        for i, child in enumerate(children):
            edge_data = gene_tree.edges[parent, child]
            edge_data["is_short"] = (i == shorter_index)
    """

    # -----------------------------------------
    # Mark shorter vs longer edges ONLY for duplication event nodes
    # -----------------------------------------
    dup_nodes = set()
    for taxon, data in duplication_events.items():
        for one in data["events"]:
            dup_nodes.add(one[-2])  # node ID of duplication event
    
    for parent in dup_nodes:
        if parent not in gene_tree:
            continue
        children = list(gene_tree.successors(parent))
        if len(children) != 2:
            continue  # only process exactly 2 children
    
        lengths = [gene_tree.edges[parent, child].get("length", 0.1) for child in children]
        shorter_index = lengths.index(min(lengths))
        
        for i, child in enumerate(children):
            edge_data = gene_tree.edges[parent, child]
            edge_data["is_short"] = (i == shorter_index)

    # Add edges
    """
    for u, v, data in gene_tree.edges(data=True):
        length = data.get("length", 0.1)
        net.add_edge(u, v, title=f"length = {length}")
    """

    """
    for u, v, data in gene_tree.edges(data=True):
        length = data.get("length", 0.1)
        
        if data.get("is_short", False):
            # Shorter edge → wider
            net.add_edge(
                u,
                v,
                title=f"length = {length}",
                width=4,             # thicker
                dashes=False,
                color="black"
            )
        else:
            # Longer edge → dashed
            net.add_edge(
                u,
                v,
                title=f"length = {length}",
                width=2,
                dashes=True,
                color="black"
            )
        """
    for u, v, data in gene_tree.edges(data=True):
        length = data.get("length", 0.1)
    
        if data.get("is_short", False):
            # Duplication-event edge → wider + arrows
            net.add_edge(u, v, width=5, color="black", dashes=False, arrows="to")
        elif "is_short" in data:
            # Duplication-event edge → thinner + dashed + arrows
            net.add_edge(u, v, width=3.5, color="rgba(0,0,0,0.75)", dashes=True, arrows="to")
        else:
            # Normal edge → no arrows
            net.add_edge(u, v, width=2, color="black", dashes=False, arrows="")

    # Disable physics (we control positions)




    options_dict = {
    "physics": {"enabled": False},
    "edges": {
        "smooth": False,
        "arrows": {"to": {"enabled": False}}
    },
    "interaction": {
        "dragNodes": True,
        "dragView": True,
        "zoomView": True,
        "navigationButtons": True
    },
    "layout": {"hierarchical": False}
    }
    
    net.options = options_dict
 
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

    

               
 
    import json

    options_dict = {
        "physics": {"enabled": False},
        "edges": {
            "smooth": False,
            "arrows": {"to": {"enabled": False}}
        },
        "interaction": {
            "dragNodes": True,
            "dragView": True,
            "zoomView": True,
            "navigationButtons": True
        },
        "layout": {"hierarchical": False}
    }
    

    net.options = (options_dict)

    


    html = html.replace("<body>", "<body>" + custom_controls)

    # -------------------------------------------------
    # 5️⃣ Save file
    # -------------------------------------------------

    
    html_file=(o5_dir_path+"/")*bool(o5_dir_path)+filename
    with open(html_file, "w", encoding="utf-8") as f:
        f.write(html)

    if interactivity:
        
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
        panel.style.lineHeight = "4px";
        panel.style.border = "1px solid black";
        panel.style.padding = "10px";
        panel.style.zIndex = 9999;
        panel.style.maxHeight = "80%";
        panel.style.overflowY = "auto";
        panel.style.cursor = "move";
        
        document.body.appendChild(panel);
        makeDraggable(panel);
    }}
    panel.innerHTML = "";
    proteinsInPanel.forEach(function(protein){{
        if(!alignmentData[protein]) return;
        var seqDiv = document.createElement("div");
        seqDiv.style.marginBottom = "10px";
        seqDiv.innerHTML = `<b>${{protein}}</b> <button onclick="removeProtein('${{protein}}')">❌</button><pre>${{alignmentData[protein]}}</pre>`;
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

        import json

        # first_occurrences is your Python dict from earlier
        first_occurrences_json = json.dumps(first_occurrences)

        a_bit = f"""
        <script>
            var first_occurrences = {first_occurrences_json};
        </script>
        """



        
        idk=a_bit+"""<script>
window.addEventListener("load", function() {
    if (!window.network) {
        console.error("window.network not ready yet!");
        return;
    }

    let bgNodesEdges = [];
    let bgEdgeIds = [];

    console.log("first_occurrences")
    console.log(first_occurrences)

    // click handler for nodes
    window.network.on("click", function(params) {
        var nodes = window.network.body.data.nodes;
        var edges = window.network.body.data.edges;


        ////////////////////////////////////////////////////////////////////////////////////
        
        // Get the first clicked node's ID
        var nodeId = params.nodes[0];
        /*
        // Fetch data for that specific node
        var nodeData = window.network.body.data.nodes.get(nodeId);
    
        console.log("Clicked node ID:", nodeId);
        console.log("Clicked node data:", nodeData);  // should now have only this node
    
        // Access your custom attributes
        console.log("Protein:", nodeData.protein);
        console.log("Taxon:", nodeData.taxon);
    
        // Optional: only if attribute exists
        if ('protein' in nodeData) console.log("Protein exists:", nodeData.protein);
        if ('taxon' in nodeData) console.log("Taxon exists:", nodeData.taxon);
        */


        var nodeId = params.nodes[0];
    if (nodeId === undefined) {}
    else{

    // Get the node data or data from node derived from halo
    //var nodeData = window.network.body.data.nodes.get(nodeId);
    var nodeData;
    
    if (String(nodeId).startsWith("bg_")) {
        // It's a halo: extract original node ID
        // Halo IDs: "bg_123" or "bg_protein_456" etc.
        var originalId;
        if (String(nodeId).startsWith("bg_protein_")) {
            originalId = String(nodeId).slice("bg_protein_".length);
        } else {
            originalId = String(nodeId).slice("bg_".length);
        }
        console.log(originalId)
        nodeData = window.network.body.data.nodes.get(Number(originalId));
    } else {
        // Normal tree node
        nodeData = window.network.body.data.nodes.get((nodeId));
    }

    
    /**/

    

    ////////////////////////////////////////////////////////////////////////////////////
    // Infer taxon from node attributes

    var inferredTaxon = null;

    if (nodeData.taxon.length>2) {
        // Directly from taxon field
        inferredTaxon = nodeData.taxon.trim().replace(/^'|'$/g, '');  // remove quotes if present
    } else if (nodeData.protein) {
        // From protein: split by "__" and replace "_" with " "
        inferredTaxon = nodeData.protein.split("__")[0].replace(/_/g, " ").trim();
    }

    if (!inferredTaxon) {
        console.log("Cannot infer taxon for node", nodeId);
        //return;
    }

    ////////////////////////////////////////////////////////////////////////////////////
    // Lookup first occurrences for this taxon

    // Assuming you passed `first_occurrences` from Python to JS as a global variable
    var firstNodes = first_occurrences[inferredTaxon];

    if (!firstNodes || firstNodes.length === 0) {
        console.log("No first occurrences found for taxon:", inferredTaxon);
    } else {
        console.log("First occurrence nodes for taxon:", inferredTaxon, firstNodes);
        //alert("First occurrence nodes for taxon " + inferredTaxon + ": " + firstNodes.join(", "));


        ////////succeeded finding same taxon

        let proteinPrefix = null;
        
        for (let fnid of firstNodes) {
            let fn = nodes.get(fnid);
            if (fn && fn.protein) {
                proteinPrefix = fn.protein.split("__")[0];
                break;
            }
        }

        // If at least one firstNode has protein → log all matching proteins in whole tree
        /*
        if (proteinPrefix !== null) {
        
            let matchingProteins = [];
        
            nodes.get().forEach(function(n){
                if (!n.protein) return;

                
        
                let p = n.protein.split("__")[0];
        
                if (p === proteinPrefix) {
                    matchingProteins.push({
                        id: n.id,
                        protein: n.protein
                    });
                }
            });
        
            console.log("All protein nodes with same species:", proteinPrefix, matchingProteins);
        }
        */
        /*
        if (proteinPrefix !== null) {

            console.log(proteinPrefix)

            let extraProteinNodes = [];
        
            nodes.get().forEach(function(n){
        
                if (!n.protein) return;

                console.log("checking the protein node if it is of species")
                console.log(n.id)
                console.log(n.protein)
        
                let p = n.protein.split("__")[0];
        
                // same species
                if (p === proteinPrefix) {
        
                    // ❗ exclude firstNodes (these already get halos + edge)
                    if (firstNodes.includes(n.id)) return;
        
                    extraProteinNodes.push({
                        id: n.id,
                        protein: n.protein
                    });
                }
            });
        
            console.log(
                "Protein nodes with same species BUT not in firstNodes (no big edge):",
                proteinPrefix,
                extraProteinNodes
            );
        }
        */

        
















        

    
        // Toggle: if already highlighted, remove the background nodes
        if (bgNodesEdges.length > 0) {


        
            bgNodesEdges.forEach(nid => nodes.remove({id: nid}));
            bgNodesEdges.forEach(id => {
                if (nodes.get(id)) nodes.remove({id: id}); // removes halos
                if (edges.get(id)) edges.remove({id: id}); // removes chain edges
            });
            bgNodesEdges = [];
            {};
        }
        else
        {

        /*
        */
        

        /*
        //halos for first occurences
        firstNodes.forEach(fnid => {// Add background nodes
            let fn = nodes.get(fnid);
            if (!fn) {};
    
            let bgId = "bg_" + fnid;
            bgNodesEdges.push(bgId);

            console.log("adding now a 3D node of id ",bgId,"at",fn.x,fn.y)
    
            nodes.add({
                id: bgId,
                x: fn.x,
                y: fn.y,
                shape: "dot",
                size: (fn.size || 10) * """+str(three_d_size)+""",   // make it bigger
                color: "rgba(0,0,0,0.2)",
                physics: false,
                fixed: false,
                zIndex: -1           // behind normal nodes
            });
        }); 
        */

        

        let haloTargets = new Set();

        // 1️⃣ always include firstNodes
        firstNodes.forEach(id => haloTargets.add(id));
        
        // 2️⃣ optionally add same-protein nodes
        if (proteinPrefix !== null) {
            nodes.get().forEach(function(n){
        
                if (!n.protein) return;
        
                let p = n.protein.split("__")[0];
        
                if (p === proteinPrefix) {
                    haloTargets.add(n.id);  // Set prevents duplicates automatically
                }
            });
        }

        haloTargets.forEach(function(id){

            let fn = nodes.get(id);
            if (!fn) return;
        
            let isFirst = firstNodes.includes(id);
        
            let bgId = isFirst ? "bg_" + id : "bg_protein_" + id;
        
            bgNodesEdges.push(bgId);
        
            nodes.add({
                id: bgId,
                x: fn.x,
                y: fn.y,
                shape: "dot",
                size: (fn.size || 10) * """+str(three_d_size)+""" * (isFirst ? 1 : 0.5),
                color: isFirst ? "rgba(0,0,0,0.2)" : "rgba(0,0,0,0.15)",
                physics: false,
                fixed: false,
                zIndex: -1
            });
        });




        //be vertical giant transparent chain edge between firstNodes
        firstNodes.sort(function(a,b){
            return nodes.get(a).y - nodes.get(b).y;
        });
        ;
        for (let i = 0; i < firstNodes.length - 1; i++) {

            let edgeId = "bg_edge_" + firstNodes[i] + "_" + firstNodes[i+1];
        
            bgNodesEdges.push(edgeId);


            let fn = nodes.get(firstNodes[i]);
        
            edges.add({
                id: edgeId,
                from: firstNodes[i],
                to: firstNodes[i+1],
                width: (fn.size || 10) *2*"""+str(three_d_size)+""",
                color: {
                    color: "rgba(0,0,0,0.075)",
                    highlight: "rgba(0,0,0,0.075)",
                    hover: "rgba(0,0,0,0.075)"
                },
                physics: false,
                smooth: false,
                arrows: ""
            });
        }

        //console.log("extra halo")
        /*
        //extra halos for same protein prefix(if any) but not for first occurences
        if (proteinPrefix !== null) {
        
            #console.log("proteinPrefix")
            #console.log(proteinPrefix)
            nodes.get().forEach(function(n){
                if (!n.protein) return;
                let p = n.protein.split("__")[0];        
                // same protein group
                if (p === proteinPrefix) {
        
                    // skip the already processed firstNodes
                    if (firstNodes.includes(n.id)) return;

                    #console.log("add additional halo to")
                    console.log(n.id)
        
                    let bgId = "bg_protein_" + n.id;

                    let fnid = nodes.get(n.id); // fn = current node data including its latest x/y

                    let fnPos = window.network.getPositions([fnid])[fnid];
        
                    bgNodesEdges.push(bgId);

                    #console.log("adding the additional halo to")
                    console.log(n.id)

                           
                    nodes.add({
                        id: bgId,
                        x: fnPos.x,
                        y: fnPos.y,
                        shape: "dot",
                        size: (n.size || 10) * """+str(three_d_size)+""",
                        color: "rgba(0,0,0,0.15)",
                        physics: false,
                        fixed: false,
                        zIndex: -1
                    });
                    
                }
        
            });
            
        }
        */
        
        
        
        
        
        
        }
        ////////
    }
    }
    ////////////////////////////////////////////////////////////////////////////////////


        


        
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

        script_about_navigating_by_keyboard_arrows=\
        """
        <script>
        document.addEventListener("keydown", function(event){
        
            if (!window.network) return;
        
            let step = 10000;  // speed of movement
        
            let moveX = 0;
            let moveY = 0;
        
            if (event.key === "ArrowUp") moveY = -step;
            if (event.key === "ArrowDown") moveY = step;
            if (event.key === "ArrowLeft") moveX = -step;
            if (event.key === "ArrowRight") moveX = step;
        
            if (moveX === 0 && moveY === 0) return;
        
            // Get current view position
            let pos = window.network.getViewPosition();
        
            // Move camera
            window.network.moveTo({
                position: {
                    x: pos.x + moveX,
                    y: pos.y + moveY
                },
                animation: false
            });
        
            event.preventDefault(); // stop page scrolling
        });
        </script>
        """


        html_content = html_content.replace("</body>", clustal_panel_js + idk + script_about_navigating_by_keyboard_arrows + "</body>")

        
        
        with open(html_file, "w") as f:
            f.write(html_content)
        
        print(f"Taxon highlight buttons (with toggle/reset) inserted. Open {html_file} to test.")
        


    # -------------------------------------------------
    # 6️⃣ Display in Jupyter
    # -------------------------------------------------
    if interactivity and not do_not_display_here:
        #display(HTML(html_content))
        from IPython.display import IFrame
        display(IFrame(src=html_file, width="100%", height="900px"))
    elif not do_not_display_here:display(HTML(html))

    print(f"Saved to {filename}")