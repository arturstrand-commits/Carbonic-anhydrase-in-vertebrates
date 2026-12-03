import subprocess
import sys

# Install required packages if missing
def install(package):
    subprocess.check_call([sys.executable, "-m", "pip", "install", package])

# List of packages needed
for pkg in ["dash", "plotly", "networkx", "pydot"]:
    try:
        __import__(pkg)
    except ImportError:
        install(pkg)



import os
import pandas as pd
path_to_CA_datasets="."
filenames="ca20_newick prunned.txt","ca17_newick prunned.txt","ca15_newick prunned.txt","ca10_newick prunned.txt","ca4_newick prunned.txt"
def filenameopen(dir):
    file=open(dir, 'r')
    content=file.read()
    file.close()
    return content
contents20_17_15_10_4=[filenameopen(path_to_CA_datasets+"/"+filename) for filename in filenames]
path_to_CA_datasets="."
filename="only_rffish_lineage_fix_fix.xlsx"
file_path=path_to_CA_datasets+"/"+filename
only_rffish_lineage_fix_fix = pd.read_excel(file_path)




import ast
contents20_17_15_10_4[0]=contents20_17_15_10_4[0].replace("Salvelinus_sp__IW2_2015","Salvelinus_spIW22015")
new_row = {
    "Scientific Name": "Salvelinus spIW22015",
    "lineage": "['Vertebrata', 'Gnathostomata', 'Teleostomi', 'Euteleostomi', 'Actinopterygii', "
               "'Actinopteri', 'Neopterygii', 'Teleostei', 'Osteoglossocephalai', 'Clupeocephala', "
               "'Euteleosteomorpha', 'Protacanthopterygii', 'Salmoniformes', 'Salmonidae', 'Salmoninae', "
               "'Salvelinus', 'Salvelinus spIW22015']",
"lineage_list": ast.literal_eval("['Vertebrata', 'Gnathostomata', 'Teleostomi', 'Euteleostomi', 'Actinopterygii', \
'Actinopteri', 'Neopterygii', 'Teleostei', 'Osteoglossocephalai', 'Clupeocephala', 'Euteleosteomorpha', \
'Protacanthopterygii', 'Salmoniformes', 'Salmonidae', 'Salmoninae', 'Salvelinus', 'Salvelinus spIW22015']")
}

# Append the new row
only_rffish_lineage_fix_fix = pd.concat(
    [only_rffish_lineage_fix_fix, pd.DataFrame([new_row])],
    ignore_index=True
)

# Optional: verify
only_rffish_lineage_fix_fix.tail(1)





only_rffish_lineage_fix_fix['lineage_list'] = only_rffish_lineage_fix_fix['lineage'].apply(ast.literal_eval)




newick_text=contents20_17_15_10_4[0]




import plotly.io as pio
pio.renderers.default = "notebook_connected"












import ast, re, textwrap, webbrowser
import networkx as nx
import plotly.graph_objects as go
from dash import Dash, dcc, html, Input, Output
from networkx.drawing.nx_pydot import graphviz_layout

# -----------------------------
# Adjustable spacing
# -----------------------------
BASE_GREY_OFFSET = 0.5*30   # starting level above neutral tree line
LINE_VERTICAL_SPACING = 0.5*50  # uniform spacing between stacked lines (grey and colored)

# -----------------------------
# INPUT DATA
# -----------------------------
newick_text = contents20_17_15_10_4[0]
df = only_rffish_lineage_fix_fix.copy()

# -----------------------------
# Extract species
# -----------------------------
species_set = set()
for token in re.split(r"[(),:;]", newick_text):
    token = token.strip()
    if "__" in token:
        species_set.add(token.split("__")[0].replace("_"," ").strip())
species_list = sorted(species_set)

df = df[df["Scientific Name"].isin(species_list)].copy()
df["lineage_list"] = df["lineage"].apply(ast.literal_eval)

# -----------------------------
# Build tree
# -----------------------------
G = nx.DiGraph()
for lineage in df["lineage_list"]:
    for i in range(len(lineage)-1):
        G.add_edge(lineage[i], lineage[i+1])

def simplify_tree(G):
    H = G.copy()
    for node in list(H.nodes()):
        if H.in_degree(node)==1 and H.out_degree(node)==1:
            parent = next(H.predecessors(node))
            child = next(H.successors(node))
            H.add_edge(parent, child)
            H.remove_node(node)
    return H

G = simplify_tree(G)
G.graph["graph"] = {"rankdir":"LR","nodesep":"1.5","ranksep":"8.0"}
pos = graphviz_layout(G, prog="dot")

# -----------------------------
# Wrap labels
# -----------------------------
def wrap_label(label, width=20):
    return "<br>".join(textwrap.wrap(label, width=width))
labels = {n: wrap_label(n, width=20) for n in G.nodes()}

# -----------------------------
# Map proteins to species
# -----------------------------
protein_to_species = {}
tokens = newick_text.replace("("," ").replace(")"," ").replace(","," ").split()
for token in tokens:
    token = token.strip()
    if "__" in token:
        species_name = token.split("__")[0].replace("_"," ").strip()
        protein_to_species[token] = species_name

color_palette = ['red','blue','green','orange','purple','brown','pink','cyan','magenta']
protein_colors = {prot: color_palette[i % len(color_palette)] for i, prot in enumerate(protein_to_species.keys())}

# -----------------------------
# Tree edges
# -----------------------------
edge_x, edge_y = [], []
for u,v in G.edges():
    x0,y0 = pos[u]
    x1,y1 = pos[v]
    edge_x.extend([x0,x1,None])
    edge_y.extend([y0,y1,None])
edge_trace = go.Scatter(x=edge_x, y=edge_y, mode="lines",
                        line=dict(color="#999", width=1), hoverinfo="none")

# -----------------------------
# Node trace
# -----------------------------
def make_node_trace(selected=None):
    node_x,node_y,node_text,colors = [],[],[],[]
    for n in G.nodes():
        x,y = pos[n]
        node_x.append(x)
        node_y.append(y)
        node_text.append(labels[n])
        colors.append("orange" if n==selected else "skyblue")
    return go.Scatter(x=node_x, y=node_y, mode="markers+text",
                      text=node_text, textposition="middle center",
                      hoverinfo="text",
                      marker=dict(size=22,color=colors,line=dict(width=2,color="#333")))

# -----------------------------
# Protein lines
# -----------------------------
def get_lineage_path(species):
    path = [species]
    while True:
        preds = list(G.predecessors(species))
        if not preds: break
        species = preds[0]
        path.insert(0,species)
    return path

def get_descendants(node):
    return list(nx.descendants(G,node)) + [node]

def make_protein_lines(selected_node=None):
    """
    Build grey and colored protein lines with proper vertical spacing.
    Grey lines: existing proteins (from origin through descendants)
    Colored lines: duplications starting at clicked node, under grey line
    """
    lines = []
    offsets = {}  # stacking index per protein

    for prot, species in protein_to_species.items():
        if species not in pos or selected_node is None:
            continue

        lineage = get_lineage_path(species)
        if selected_node not in lineage:
            continue

        # Determine the nodes along which the grey line should go:
        descendants = get_descendants(selected_node)
        path_nodes = [n for n in lineage if lineage.index(n) <= lineage.index(selected_node) or n in descendants]

        # Determine stacking index for this protein
        stack_idx = offsets.get(prot, 0)

        # Uniform spacing applied: grey line above neutral line
        y_grey = [pos[n][1] + BASE_GREY_OFFSET + LINE_VERTICAL_SPACING * stack_idx for n in path_nodes]
        x_grey = [pos[n][0] for n in path_nodes]

        lines.append(
            go.Scatter(
                x=x_grey,
                y=y_grey,
                mode="lines",
                line=dict(color="grey", width=2),
                hoverinfo="text",
                text=f"{prot} ({species})"
            )
        )

        # Colored duplication line: start at clicked node → descendants, below grey line
        dup_nodes = [n for n in path_nodes if lineage.index(n) >= lineage.index(selected_node)]
        if dup_nodes:
            y_colored = [pos[n][1] + BASE_GREY_OFFSET + LINE_VERTICAL_SPACING * stack_idx - LINE_VERTICAL_SPACING for n in dup_nodes]
            x_colored = [pos[n][0] for n in dup_nodes]

            lines.append(
                go.Scatter(
                    x=x_colored,
                    y=y_colored,
                    mode="lines",
                    line=dict(color=protein_colors[prot], width=3),
                    hoverinfo="text",
                    text=f"{prot} duplication"
                )
            )

        offsets[prot] = stack_idx + 1

    return lines


# -----------------------------
# Initial figure
# -----------------------------
fig = go.Figure(data=[edge_trace, make_node_trace()])
fig.update_layout(showlegend=False, hovermode="closest",
                  margin=dict(l=50,r=50,t=50,b=50),
                  xaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
                  yaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
                  width=2500, height=4500)

# -----------------------------
# Dash app
# -----------------------------
app = Dash(__name__)
app.layout = html.Div([
    dcc.Graph(id="tree", figure=fig),
    html.Div(id="status")
])

@app.callback(
    Output("tree","figure"),
    Output("status","children"),
    Input("tree","clickData")
)
def update_proteins(clickData):
    selected = None
    if clickData:
        selected = clickData["points"][0]["text"].split("<br>")[0]
    new_fig = go.Figure(data=[edge_trace, make_node_trace(selected)] + make_protein_lines(selected))
    new_fig.update_layout(fig.layout)
    return new_fig, f"Selected node: {selected}" if selected else "No node selected"

# -----------------------------
# Open browser and run
# -----------------------------
webbrowser.open_new_tab("http://127.0.0.1:8050")
if __name__=="__main__":
    app.run(debug=True, use_reloader=False, port=8050)
