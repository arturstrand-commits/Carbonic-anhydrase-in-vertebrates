import gi
gi.require_version("Gimp", "3.0")
from gi.repository import Gimp


images = Gimp.get_images()
if not images:
    print("No image open.")
    raise SystemExit

image = images[0]


# ----------------------------
# CONFIG
# ----------------------------
TARGET = "report"


# ----------------------------
# SAFE GROUP CHECK
# ----------------------------
def is_group(layer):
    try:
        return len(layer.get_children()) > 0
    except:
        return False


# ----------------------------
# TOP-LEVEL DETECTION
# ----------------------------
def get_top_level(layer):
    parent = layer.get_parent()

    last = "root"

    while parent and parent != image:
        last = parent.get_name()
        parent = parent.get_parent()

    return last


# ----------------------------
# MAIN SAFE TRAVERSAL
# ----------------------------
def walk_layers(layers, backgrounds, counts):

    for layer in layers:

        # GROUP → recurse using get_children()
        try:
            children = layer.get_children()
            if children:
                walk_layers(children, backgrounds, counts)
                continue
        except:
            pass

        # NORMAL LAYER
        name = layer.get_name()

        if TARGET.lower() in name.lower():
            backgrounds.append(layer)

            top = get_top_level(layer)
            counts[top] = counts.get(top, 0) + 1


# ----------------------------
# RUN
# ----------------------------
backgrounds = []
counts = {}

print("\n==============================")
print(" REPORT LAYER ANALYSIS (FIXED)")
print("==============================\n")

top_layers = image.get_layers()

walk_layers(top_layers, backgrounds, counts)


# ----------------------------
# OUTPUT
# ----------------------------
print("Total 'report' layers:", len(backgrounds))
print("\nBreakdown by top-level folder:\n")

for k, v in counts.items():
    print(f"{k}: {v}")

print("\n==============================")
print(" DONE")
print("==============================\n")


#reporting of backgrounds is done



def find_layer_by_name(container, target):
    try:
        children = container.get_children()
    except:
        return None

    for child in children:

        name = child.get_name()

        if name.lower() == target.lower():
            return child

        if hasattr(child, "get_children"):
            found = find_layer_by_name(child, target)
            if found:
                return found

    return None
    
    
from gi.repository import Gtk

def ask_user_stop():
    dialog = Gtk.MessageDialog(
        None,
        0,
        Gtk.MessageType.QUESTION,
        Gtk.ButtonsType.YES_NO,
        "Continue synteny generation?"
    )

    dialog.format_secondary_text("Click NO to stop the loop.")

    response = dialog.run()
    dialog.destroy()

    return response == Gtk.ResponseType.YES
    
    
def get_rect(layer):
    try:
        #print("trying to get offsets")
        offsets = layer.get_offsets()

        # handle GIMP 3 weird tuple forms
        if isinstance(offsets, tuple) and len(offsets) == 3:
            _, x, y = offsets
        else:
            x, y = offsets
        #print("succeeded getting offsets")

        return (x, y, layer.get_width(), layer.get_height())

    except Exception as e:
        #print("error",e)
        return (0, 0, 0, 0)


def intersection_area(r1, r2):
    x1, y1, w1, h1 = r1
    x2, y2, w2, h2 = r2

    xa = max(x1, x2)
    ya = max(y1, y2)
    xb = min(x1 + w1, x2 + w2)
    yb = min(y1 + h1, y2 + h2)

    if xb <= xa or yb <= ya:
        return 0

    return (xb - xa) * (yb - ya)
    


    for y in range(height):
        for x in range(width):

            if (x, y) in visited:
                continue

            if not pixel_exists(x, y):
                continue

            comp = flood_fill(x, y)

            if comp:
                components.append(comp)

    return components

    def flood_fill(x, y):
        stack = [(x, y)]
        coords = []

        while stack:
            cx, cy = stack.pop()

            if cx < 0 or cy < 0 or cx >= width or cy >= height:
                continue
            if visited[cy, cx]:
                continue
            if alpha[cy, cx] == 0:
                continue

            visited[cy, cx] = True
            coords.append((cx, cy))

            for dx in [-1, 0, 1]:
                for dy in [-1, 0, 1]:
                    if dx != 0 or dy != 0:
                        stack.append((cx + dx, cy + dy))

        return coords

    for y in range(height):
        for x in range(width):
            if alpha[y, x] > 0 and not visited[y, x]:
                coords = flood_fill(x, y)
                if coords:
                    components.append(coords)

    return components
    

#what background has what layers on it
# -------------------------------------------------
# NEW LOGIC
# -------------------------------------------------


def collect_top_draw_layers(image, backgrounds):

    classified = {}

    top_layers = image.get_layers()

    for layer in top_layers:

        # ---------------------------------
        # skip groups/folders
        # ---------------------------------
        try:
            children = layer.get_children()
            if children:
                continue
        except:
            pass

        # ---------------------------------
        # skip background layers themselves
        # ---------------------------------
        if layer in backgrounds:
            continue

        # optional: skip invisible layers
        try:
            if not layer.get_visible():
                continue
        except:
            pass

        layer_rect = get_rect(layer)

        best_bg = None
        best_overlap = 0

        # ---------------------------------
        # compare against all backgrounds
        # ---------------------------------
        for bg in backgrounds:

            bg_rect = get_rect(bg)

            overlap = intersection_area(
                layer_rect,
                bg_rect
            )

            if overlap > best_overlap:
                best_overlap = overlap
                best_bg = bg

        # ---------------------------------
        # classify
        # ---------------------------------
        if best_bg:

            bg_name = best_bg.get_name()

            if bg_name not in classified:
                classified[bg_name] = []

            classified[bg_name].append(layer)

            print(
                f"{layer.get_name()} "
                f"-> {bg_name} "
                f"(overlap={best_overlap})"
            )

        else:

            print(
                f"{layer.get_name()} "
                f"-> NO MATCH"
            )

    return classified


# -------------------------------------------------
# RUN
# -------------------------------------------------

print("\n==============================")
print(" CLASSIFYING TOP LAYERS")
print("==============================\n")

classified = collect_top_draw_layers(
    image,
    backgrounds
)

print("\n==============================")
print(" RESULTS")
print("==============================\n")

for bg_name, layers in classified.items():

    print(f"\nBACKGROUND: {bg_name}")

    for l in layers:
        print("  -", l.get_name())
        
        
        









#folder structure
# -----------------------------------------
# PRINT FOLDER/LAYER STRUCTURE
# -----------------------------------------

def print_structure(layer, depth=0):

    indent = "    " * depth

    # folder/group
    try:
        children = layer.get_children()

        if children:
            print(f"{indent}[GROUP] {layer.get_name()}")

            for child in children:
                print_structure(child, depth + 1)

            return
    except:
        pass

    # normal layer
    print(f"{indent}- {layer.get_name()}")


# -----------------------------------------
# RUN
# -----------------------------------------

print("\n==============================")
print(" LAYER STRUCTURE")
print("==============================\n")

for layer in image.get_layers():

    # ignore non-folders on top level
    try:
        children = layer.get_children()

        if children:
            print_structure(layer)

    except:
        pass

print("\n==============================")
print(" DONE")
print("==============================\n")


























#the actual stacking along Y of folder contents and groups
# ---------------------------------------------------------
# DRY RUN ONLY
# ---------------------------------------------------------
#
# DOES NOT MOVE ANYTHING
#
# Only prints:
# - group order
# - folder order
# - calculated Y positions
# - layer positions that WOULD happen
#
# Safe for debugging huge projects.
#
# ---------------------------------------------------------

SPACING_BETWEEN_SPECIES = 120
SPACING_BETWEEN_GROUPS = 300


# ---------------------------------------------------------
# HELPERS
# ---------------------------------------------------------

def is_group(layer):

    try:
        return len(layer.get_children()) > 0
    except:
        return False


def get_children(layer):

    try:
        return list(layer.get_children())
    except:
        return []


def find_background_layer(folder):

    for child in get_children(folder):

        if child.get_name().endswith("report.png"):
            return child

    return None


def get_offsets_safe(layer):

    try:
        offsets = layer.get_offsets()

        if len(offsets) == 3:
            _, x, y = offsets
        else:
            x, y = offsets

        return x, y

    except:
        return 0, 0


# ---------------------------------------------------------
# MAIN
# ---------------------------------------------------------

current_y = 0

print("\n======================================")
print(" DRY RUN STACKING PREVIEW")
print("======================================\n")

top_groups = image.get_layers()

group_index = 1

for top_group in top_groups:

    if not is_group(top_group):
        continue

    print("\n################################################")
    print(f"GROUP {group_index}: {top_group.get_name()}")
    print("################################################\n")

    species_folders = []

    for child in get_children(top_group):

        if not is_group(child):
            continue

        if child.get_name().endswith("_F"):
            species_folders.append(child)

    species_index = 1

    for folder in species_folders:

        print("--------------------------------------")
        print(
            f"SPECIES {species_index}: "
            f"{folder.get_name()}"
        )

        bg = find_background_layer(folder)

        if not bg:

            print("  NO BACKGROUND FOUND")
            print("--------------------------------------\n")

            species_index += 1
            continue

        bg_x, bg_y = get_offsets_safe(bg)

        bg_h = bg.get_height()

        desired_y = current_y

        dy = desired_y - bg_y

        print(
            f"  BACKGROUND: {bg.get_name()}"
        )

        print(
            f"  CURRENT BG Y: {bg_y}"
        )

        print(
            f"  TARGET BG Y:  {desired_y}"
        )

        print(
            f"  DELTA Y:      {dy}"
        )

        print(
            f"  BG HEIGHT:    {bg_h}"
        )

        print("\n  LAYERS INSIDE FOLDER:\n")

        layer_index = 1

        for child in get_children(folder):

            cx, cy = get_offsets_safe(child)

            new_y = cy + dy

            print(
                f"    [{layer_index}] "
                f"{child.get_name()}"
            )

            print(
                f"         current_y={cy}"
            )

            print(
                f"         target_y ={new_y}"
            )

            layer_index += 1

        print("--------------------------------------\n")

        current_y += (
            bg_h +
            SPACING_BETWEEN_SPECIES
        )

        species_index += 1

    current_y += SPACING_BETWEEN_GROUPS

    group_index += 1


print("\n======================================")
print(" END OF DRY RUN")
print("======================================\n")











#Actual moving


#...
