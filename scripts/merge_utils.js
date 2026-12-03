function mergeSameLabelChildrenIfDisjointSpecies(graph) {

    const nodesDS = graph.nodes;
    const edgesDS = graph.edges;

    // remembers which branching configurations were already simulated
    const processed = new Set();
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
        
            if (isSpeciesNode(id)) {
                result.add(id);
            }
        
            for (const childId of (children.get(id) || [])) {
                for (const s of getSpeciesSet(childId)) {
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

    for (let i = 0; i < childIds.length; i++) {
        for (let j = i + 1; j < childIds.length; j++) {

            const keepId = childIds[i];
            const deleteId = childIds[j];

            const setA = getSpeciesSet(keepId);
            const setB = getSpeciesSet(deleteId);

            // common species -> leave branching alone
            if (overlap(setA, setB)) {
                console.log(
                    "NO MERGE (species overlap)",
                    keepId,
                    deleteId
                );
                continue;
            }

            console.log(
                "MERGE",
                keepId,
                "<-",
                deleteId
            );

            // reattach children
            for (const childId of (children.get(deleteId) || [])) {
                edgesDS.add({
                    from: keepId,
                    to: childId
                });
            }

            // move parent's OTHER-LABEL children under keepId
            const parentId = branching.parentId;
            
            for (const siblingId of (children.get(parentId) || [])) {
            
                // skip the same-label branching members
                if (childIds.includes(siblingId)) continue;
            
                // remove parent -> sibling
                const parentSiblingEdges = edges
                    .filter(e =>
                        e.from === parentId &&
                        e.to === siblingId
                    )
                    .map(e => e.id);
            
                edgesDS.remove(parentSiblingEdges);
            
                // add keepId -> sibling
                edgesDS.add({
                    from: keepId,
                    to: siblingId
                });
            }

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

            changed = true;
            // DEBUG
//throw new Error("FIRST MERGE REACHED");

            break;
        }

        if (changed) break;
    }

    if (changed) break;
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