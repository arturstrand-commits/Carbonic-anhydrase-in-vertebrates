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
import random

# -----------------------------
# Adjustable spacing
# -----------------------------
BASE_Y = 15                 # minimal offset from neutral tree edge
STACKED_LINES_SPACING = 25  # spacing between stacked grey lines and colored lines under them

# -----------------------------
# INPUT DATA
# -----------------------------
# You must define:
# - only_rffish_lineage_fix_fix dataframe
# - newick_text string
# For example:
# only_rffish_lineage_fix_fix['lineage_list'] = only_rffish_lineage_fix_fix['lineage'].apply(ast.literal_eval)

species_set = set()
tokens = re.split(r"[(),:;]", newick_text)
for token in tokens:
    token = token.strip()
    if "__" in token:
        species_name = token.split("__")[0].replace("_", " ").strip()
        if species_name:
            species_set.add(species_name)
species_list = sorted(species_set)

# Keep only species in tree
only_rffish_lineage_fix_fix = only_rffish_lineage_fix_fix[
    only_rffish_lineage_fix_fix["Scientific Name"].isin(species_list)
].copy()
# Convert lineage strings to lists
only_rffish_lineage_fix_fix['lineage_list'] = only_rffish_lineage_fix_fix['lineage'].apply(ast.literal_eval)

# -----------------------------
# BUILD TREE GRAPH
# -----------------------------
G = nx.DiGraph()
for lineage in only_rffish_lineage_fix_fix['lineage_list']:
    for i in range(len(lineage)-1):
        G.add_edge(lineage[i], lineage[i+1])

# -----------------------------
# Simplify tree
# -----------------------------
def simplify_tree(G):
    G_simplified = G.copy()
    for node in list(G.nodes()):
        if node not in G_simplified:
            continue
        if G_simplified.in_degree(node) == 1 and G_simplified.out_degree(node) == 1:
            parent = next(G_simplified.predecessors(node))
            child = next(G_simplified.successors(node))
            G_simplified.add_edge(parent, child)
            G_simplified.remove_node(node)
    return G_simplified

G_simplified = simplify_tree(G)

# -----------------------------
# Layout
# -----------------------------
pos = nx.nx_pydot.graphviz_layout(G_simplified, prog="dot")
for n in pos:
    pos[n] = (pos[n][1], -pos[n][0])  # left→right orientation

# -----------------------------
# Tree edges/nodes
# -----------------------------
edge_x, edge_y = [], []
for u,v in G_simplified.edges():
    x0,y0 = pos[u]; x1,y1 = pos[v]
    edge_x += [x0,x1,None]; edge_y += [y0,y1,None]

edge_trace = go.Scatter(x=edge_x, y=edge_y, mode="lines", line=dict(color="#888", width=1), hoverinfo="none")

node_x, node_y, node_text = [], [], []
for n in G_simplified.nodes():
    x,y = pos[n]
    node_x.append(x); node_y.append(y); node_text.append(n)

node_trace = go.Scatter(
    x=node_x, y=node_y, mode="markers+text", text=node_text, textposition="middle center",
    hoverinfo="text", marker=dict(size=15,color="skyblue", line_width=2)
)

# -----------------------------
# Protein info
# -----------------------------
protein_to_species = {}
tokens = newick_text.replace("(", " ").replace(")", " ").replace(",", " ").split()
for token in tokens:
    token = token.strip()
    if "__" in token:
        species_name = token.split("__")[0].replace("_", " ").strip()
        if species_name:
            protein_to_species[token] = species_name

colors_list = ["red","blue","green","orange","purple","brown","pink","cyan"]
protein_colors = {prot: random.choice(colors_list) for prot in protein_to_species.keys()}

# -----------------------------
# Helper functions
# -----------------------------
def get_lineage_path(species_name):
    for lineage in only_rffish_lineage_fix_fix['lineage_list']:
        if species_name in lineage:
            return lineage
    return []

def get_descendants(node):
    return nx.descendants(G_simplified, node)

# -----------------------------
# Protein lines (stacked, aligned)
# -----------------------------
def make_protein_lines(selected_node=None):
    if selected_node is None:
        return []

    # Determine all proteins affected by this node
    proteins_at_node = [prot for prot, species in protein_to_species.items()
                        if species in pos and selected_node in get_lineage_path(species)]
    proteins_at_node.sort()  # consistent vertical stacking

    lines = []
    for stack_idx, prot in enumerate(proteins_at_node):
        species = protein_to_species[prot]
        lineage = get_lineage_path(species)
        descendants = get_descendants(selected_node)
        path_nodes = [n for n in lineage if n in pos and (lineage.index(n) <= lineage.index(selected_node) or n in descendants)]

        # Grey line
        y_grey = [pos[n][1] + BASE_Y + STACKED_LINES_SPACING*stack_idx for n in path_nodes]
        x_grey = [pos[n][0] for n in path_nodes]
        lines.append(go.Scatter(
            x=x_grey, y=y_grey, mode="lines",
            line=dict(color="grey", width=2),
            hoverinfo="text",
            text=f"{prot} ({species})"
        ))

        # Colored line under grey
        dup_nodes = [n for n in path_nodes if lineage.index(n) >= lineage.index(selected_node)]
        if dup_nodes:
            y_colored = [y - STACKED_LINES_SPACING for y in y_grey[:len(dup_nodes)]]
            x_colored = [pos[n][0] for n in dup_nodes]
            lines.append(go.Scatter(
                x=x_colored, y=y_colored, mode="lines",
                line=dict(color=protein_colors[prot], width=3),
                hoverinfo="text",
                text=f"{prot} duplication"
            ))

    return lines

# -----------------------------
# Dash app
# -----------------------------
app = Dash(__name__)

app.layout = html.Div([
    dcc.Graph(id='tree-graph', figure=go.Figure(data=[edge_trace,node_trace],
        layout=go.Layout(showlegend=False, hovermode="closest",
                         xaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
                         yaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
                         width=2400, height=4500)))
])

@app.callback(
    Output('tree-graph','figure'),
    Input('tree-graph','clickData')
)
def update_lines(clickData):
    fig = go.Figure(data=[edge_trace,node_trace],
                    layout=go.Layout(showlegend=False, hovermode="closest",
                                     xaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
                                     yaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
                                     width=2400, height=4500))
    if clickData is not None:
        selected_node = clickData['points'][0]['text']
        protein_lines = make_protein_lines(selected_node)
        fig.add_traces(protein_lines)
    return fig

# -----------------------------
# Run app locally
# -----------------------------
if __name__ == "__main__":
    app.run(host='0.0.0.0', port=8080)
