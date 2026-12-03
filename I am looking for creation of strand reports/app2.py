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













import ast
import re
import networkx as nx
import plotly.graph_objects as go
from dash import Dash, dcc, html, Input, Output, State
from networkx.drawing.nx_pydot import graphviz_layout
import webbrowser

# -----------------------------
# INPUTS (replace with your data)
# -----------------------------
# Example: only_rffish_lineage_fix_fix is your dataframe
# newick_text is your protein tree string
# You must load them before running this script

# Replace these with your real data loading code:
# df = pd.read_csv("your_lineage_file.csv")
# newick_text = open("your_newick_file.nwk").read().strip()

# For example purposes, let's assume you already have:
# only_rffish_lineage_fix_fix (DataFrame)
# contents20_17_15_10_4 (list with newick string)

newick_text = contents20_17_15_10_4[0]

# -----------------------------
# Extract species from Newick
# -----------------------------
species_set = set()
tokens = re.split(r"[(),:;]", newick_text)

for token in tokens:
    token = token.strip()
    if "__" in token:
        species = token.split("__")[0].replace("_", " ").strip()
        if species:
            species_set.add(species)

species_list = sorted(species_set)

# -----------------------------
# Filter lineage dataframe
# -----------------------------
df = only_rffish_lineage_fix_fix[
    only_rffish_lineage_fix_fix["Scientific Name"].isin(species_list)
].copy()

df["lineage_list"] = df["lineage"].apply(ast.literal_eval)

# -----------------------------
# Build species tree
# -----------------------------
G = nx.DiGraph()
for lineage in df["lineage_list"]:
    for i in range(len(lineage) - 1):
        G.add_edge(lineage[i], lineage[i + 1])

# -----------------------------
# Simplify tree (remove non-branching nodes)
# -----------------------------
def simplify_tree(G):
    H = G.copy()
    for node in list(G.nodes()):
        if node not in H:
            continue
        if H.in_degree(node) == 1 and H.out_degree(node) == 1:
            parent = next(H.predecessors(node))
            child = next(H.successors(node))
            H.add_edge(parent, child)
            H.remove_node(node)
    return H

G = simplify_tree(G)

# -----------------------------
# Graphviz layout
# -----------------------------
G.graph["graph"] = {
    "rankdir": "LR",
    "nodesep": "1.2",
    "ranksep": "2.5"
}

pos = graphviz_layout(G, prog="dot")

# -----------------------------
# Build edges
# -----------------------------
edge_x, edge_y = [], []
for u, v in G.edges():
    x0, y0 = pos[u]
    x1, y1 = pos[v]
    edge_x.extend([x0, x1, None])
    edge_y.extend([y0, y1, None])

edge_trace = go.Scatter(
    x=edge_x, y=edge_y,
    mode="lines",
    line=dict(color="#999", width=1),
    hoverinfo="none"
)

# -----------------------------
# Node trace builder
# -----------------------------
def make_node_trace(selected=None):
    node_x, node_y, node_text, colors = [], [], [], []
    for n in G.nodes():
        x, y = pos[n]
        node_x.append(x)
        node_y.append(y)
        node_text.append(n)
        colors.append("orange" if n == selected else "skyblue")
    return go.Scatter(
        x=node_x, y=node_y,
        mode="markers+text",
        text=node_text,
        textposition="middle center",
        hoverinfo="text",
        marker=dict(size=22, color=colors, line=dict(width=2, color="#333"))
    )

# -----------------------------
# Initial figure
# -----------------------------
fig = go.Figure(
    data=[edge_trace, make_node_trace()],
    layout=go.Layout(
        showlegend=False,
        hovermode="closest",
        margin=dict(l=20, r=20, t=20, b=20),
        xaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
        yaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
        height=9000,
        width=2400
    )
)

# -----------------------------
# Dash app
# -----------------------------
app = Dash(__name__)

app.layout = html.Div([
    dcc.Store(id="selected-node"),
    html.H3("Click a node to select evolutionary present",
            style={"textAlign": "center"}),
    dcc.Graph(id="tree", figure=fig),
    html.Div(id="status", style={"textAlign": "center", "marginTop": "10px"})
])

# -----------------------------
# Click callback
# -----------------------------
@app.callback(
    Output("tree", "figure"),
    Output("status", "children"),
    Input("tree", "clickData"),
    State("selected-node", "data")
)
def select_node(clickData, selected):
    if clickData is None:
        return fig, "No node selected"
    node = clickData["points"][0]["text"]
    new_fig = go.Figure(
        data=[edge_trace, make_node_trace(node)],
        layout=fig.layout
    )
    return new_fig, f"Selected node: {node}"

# -----------------------------
# Open browser tab automatically
# -----------------------------
url = "http://127.0.0.1:8050"
webbrowser.open_new_tab(url)

# -----------------------------
# Run server
# -----------------------------
if __name__ == "__main__":
    app.run(debug=True, use_reloader=False)

