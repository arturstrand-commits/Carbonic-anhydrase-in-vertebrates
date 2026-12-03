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











# -----------------------------
# app.py: Interactive Protein Tree Visualization
# -----------------------------

import pandas as pd
import ast, re
import networkx as nx
import plotly.graph_objects as go
from dash import Dash, dcc, html, Input, Output
import plotly.graph_objects as go
import networkx as nx
import ast, re




# lineage_list already exists
only_rffish_lineage_fix_fix["lineage_list"] = (
    only_rffish_lineage_fix_fix["lineage"].apply(ast.literal_eval)
)

G = nx.DiGraph()
for lineage in only_rffish_lineage_fix_fix["lineage_list"]:
    for i in range(len(lineage) - 1):
        G.add_edge(lineage[i], lineage[i + 1])

def simplify_tree(G):
    H = G.copy()
    for n in list(H.nodes()):
        if H.in_degree(n) == 1 and H.out_degree(n) == 1:
            p = next(H.predecessors(n))
            c = next(H.successors(n))
            H.add_edge(p, c)
            H.remove_node(n)
    return H

G = simplify_tree(G)
pos = nx.nx_pydot.graphviz_layout(G, prog="dot")

# left → right
for k in pos:
    pos[k] = (pos[k][1], -pos[k][0])







protein_to_species = {}
tokens = re.split(r"[(),:;]", newick_text)

for t in tokens:
    if "__" in t:
        species = t.split("__")[0].replace("_", " ").strip()
        protein_to_species[t.strip()] = species






def get_lineage_path(species):
    path = [species]
    while True:
        preds = list(G.predecessors(path[-1]))
        if not preds:
            break
        path.append(preds[0])
    return path[::-1]

def get_descendants(node):
    return nx.descendants(G, node)











BASE_OFFSET = 15
LINE_SPACING = 25
COLOR_OFFSET = 8

protein_colors = {
    p: f"hsl({i*37 % 360},70%,45%)"
    for i, p in enumerate(protein_to_species)
}

def make_protein_lines(selected_node):
    if selected_node is None:
        return []

    tracks = []
    for prot, species in protein_to_species.items():
        if species not in pos:
            continue
        lineage = get_lineage_path(species)
        if selected_node in lineage:
            tracks.append((prot, species, lineage))

    tracks.sort(key=lambda x: (x[0], x[1]))
    lines = []

    for idx, (prot, species, lineage) in enumerate(tracks):
        descendants = get_descendants(selected_node)

        path_nodes = [
            n for n in lineage
            if n in pos and (
                lineage.index(n) <= lineage.index(selected_node)
                or n in descendants
            )
        ]

        x = [pos[n][0] for n in path_nodes]
        y = [
            pos[n][1] + BASE_OFFSET + LINE_SPACING * idx
            for n in path_nodes
        ]

        # Grey line
        lines.append(go.Scatter(
            x=x, y=y,
            mode="lines",
            line=dict(color="grey", width=2),
            hoverinfo="text",
            text=f"{prot} ({species})"
        ))

        # Colored duplication line
        dup_nodes = [
            n for n in path_nodes
            if lineage.index(n) >= lineage.index(selected_node)
        ]
        if dup_nodes:
            x2 = [pos[n][0] for n in dup_nodes]
            y2 = [
                pos[n][1] + BASE_OFFSET + LINE_SPACING * idx - COLOR_OFFSET
                for n in dup_nodes
            ]
            lines.append(go.Scatter(
                x=x2, y=y2,
                mode="lines",
                line=dict(color=protein_colors[prot], width=3),
                hoverinfo="text",
                text=f"{prot} duplication ({species})"
            ))

    return lines












app = Dash(__name__)

edge_x, edge_y = [], []
for u, v in G.edges():
    edge_x += [pos[u][0], pos[v][0], None]
    edge_y += [pos[u][1], pos[v][1], None]

tree_edges = go.Scatter(
    x=edge_x, y=edge_y,
    mode="lines",
    line=dict(color="#888", width=1),
    hoverinfo="none"
)

node_trace = go.Scatter(
    x=[pos[n][0] for n in G.nodes()],
    y=[pos[n][1] for n in G.nodes()],
    mode="markers+text",
    text=list(G.nodes()),
    textposition="middle center",
    marker=dict(size=12, color="skyblue"),
    hoverinfo="text"
)

fig_base = go.Figure(
    data=[tree_edges, node_trace],
    layout=go.Layout(
        hovermode="closest",
        width=2600,
        height=1400,
        xaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
        yaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
    )
)

app.layout = html.Div([
    dcc.Graph(id="tree", figure=fig_base)
])

@app.callback(
    Output("tree", "figure"),
    Input("tree", "clickData")
)
def update(clickData):
    fig = fig_base.to_dict()
    if clickData:
        node = clickData["points"][0]["text"]
        fig["data"] += make_protein_lines(node)
    return fig











# -----------------------------
# Run app locally
# -----------------------------
if __name__ == "__main__":
    app.run(port=8051, debug=True)
