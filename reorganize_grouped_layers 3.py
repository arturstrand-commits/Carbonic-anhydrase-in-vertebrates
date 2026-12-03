import gi
gi.require_version("Gimp", "3.0")
from gi.repository import Gimp

images = Gimp.get_images()
image = images[0]


"""
STACK SPECIES FOLDERS BY BACKGROUND LAYER
----------------------------------------
REAL MOVEMENT VERSION (FIXED)
- Step mode SAFE (no input() crash)
- Proper group bounds tracking
- Stable GIMP console execution
"""

Gimp.context_push()
image.undo_group_start()

# ============================================================
# SETTINGS
# ============================================================

SPACING_BETWEEN_SPECIES = 120
SPACING_BETWEEN_GROUPS = 300

DRY_RUN = False
VERBOSE = False
STEP_MODE = False


# ============================================================
# DEBUG
# ============================================================

MOVE_COUNT = 0


# ============================================================
# SAFE PAUSE (IMPORTANT FIX)
# ============================================================

def pause(msg=""):
    if STEP_MODE:
        print("\n================================")
        print(msg)
        print("================================\n")


# ============================================================
# HELPERS
# ============================================================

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

        name = child.get_name().lower()

        if "island report" in name:
            return child

    return None


def get_offsets_safe(layer):
    try:
        offsets = layer.get_offsets()

        # GIMP 3 returns: (success, x, y)
        if len(offsets) == 3:
            success, x, y = offsets
            return x, y

        # fallback
        elif len(offsets) == 2:
            x, y = offsets
            return x, y

    except:
        pass

    return 0, 0


# ============================================================
# MOVE FUNCTION
# ============================================================

def move_layer(layer, dx, dy):

    global MOVE_COUNT

    if DRY_RUN:
        return

    try:
        x, y = get_offsets_safe(layer)

        # IMPORTANT:
        # X stays EXACTLY SAME
        # only Y changes

        new_x = x
        new_y = y + dy

        layer.set_offsets(new_x, new_y)

        MOVE_COUNT += 1

    except Exception as e:
        print("MOVE FAILED:", e)


# ============================================================
# MAIN
# ============================================================

current_y = 0

print("\n======================================")
print(" STACKING START ")
print("======================================\n")

top_groups = image.get_layers()

group_index = 1

for top_group in top_groups:

    if not is_group(top_group):
        continue

    print("\n======================================")
    print(f"GROUP {group_index}: {top_group.get_name()}")
    print("======================================")

    pause("Next group?")

    group_y_start = current_y
    group_max_y = current_y

    species_folders = []

    for child in get_children(top_group):
        if is_group(child) and child.get_name().endswith("_F"):
            species_folders.append(child)

    species_index = 1

    for folder in species_folders:

        print("\n--------------------------------------")
        print(f"SPECIES {species_index}: {folder.get_name()}")

        pause("Next species?")

        bg = find_background_layer(folder)

        if not bg:
            print("NO BACKGROUND FOUND")
            species_index += 1
            continue

        bg_x, bg_y = get_offsets_safe(bg)
        bg_h = bg.get_height()

        desired_y = current_y
        dy = desired_y - bg_y

        print(f"BG Y      : {bg_y}")
        print(f"TARGET Y  : {desired_y}")
        print(f"DELTA Y   : {dy}")
        print(f"HEIGHT    : {bg_h}")

        layer_index = 1

        for child in get_children(folder):
            if is_group(child):
                continue
            cx, cy = get_offsets_safe(child)
            new_y = cy + dy

            #print(f"  [{layer_index}] {child.get_name()}")
            #print(f"       {cy} -> {new_y}")

            if not DRY_RUN:
                move_layer(child, 0, dy)

            layer_index += 1

        # update tracking
        group_max_y = max(group_max_y, current_y + bg_h)
        current_y += bg_h + SPACING_BETWEEN_SPECIES

        species_index += 1

    # ========================================================
    # GROUP BOUNDS (FIXED LOGIC)
    # ========================================================

    group_y_end = group_max_y

    print("\n======================================")
    print("GROUP BOUNDS")
    print("======================================")
    print(f"TOP    Y: {group_y_start}")
    print(f"BOTTOM Y: {group_y_end}")
    print(f"HEIGHT  : {group_y_end - group_y_start}")

    # spacing between groups
    current_y = group_y_end + SPACING_BETWEEN_GROUPS

    group_index += 1

image.undo_group_end()
Gimp.context_pop()
print("\n======================================")
print("DONE")
print("======================================")
print(f"TOTAL MOVES: {MOVE_COUNT}")


