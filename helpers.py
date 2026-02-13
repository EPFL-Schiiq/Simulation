from qiskit.circuit import Gate
import numpy as np
from qiskit.circuit.library import RXGate, RYGate, RZGate
from qiskit import QuantumCircuit
import networkx as nx
import matplotlib.pyplot as plt
import scipy.linalg as linalg

def walshMatrix(layer, couplings_matrix):
    """Builds the walsh matrix of a given layer. If the layer has no cnots, this is trivial.
     This follows the logic from section 3.4, notably the merging of nodes (qubits) undergoing a cnot, and the colouring"""
    desiredCouplings = []
    for gate in layer:
        if gate[0] != "wait": #ie this is not a cx layer; no walsh pattern should be applied since it is comparatively very fast
            return np.ones((couplings_matrix.shape[0],1))
        else: desiredCouplings.append(gate[1])
    activeCouplings = couplings_matrix
    print(desiredCouplings)
    
    G = nx.from_numpy_array(couplings_matrix)
    pos = nx.spring_layout(G, scale=0.5)
    nx.draw(G,
    pos=pos,
    with_labels=True,
    cmap=plt.cm.tab10,
    node_size=3000,
    font_size=30,
    width=3
    )

    for coupling in desiredCouplings:
        u,v = coupling
        G = nx.contracted_nodes(G, u, v, self_loops=False)
        new_label = tuple(sorted((u, v)))
        G = nx.relabel_nodes(G, {u: new_label})

    coloring = nx.coloring.greedy_color(G,strategy="largest_first")  # good default, for the simple graphs we look at here, this should return the minimal colouring
    print(coloring)
    numColors = max(coloring.values()) + 1

    numCols = 1
    while numCols < numColors: #note that this is not optimal, non powers of 2 also exist
        numCols *= 2
    print(numCols)
    plt.show()
    plt.figure()
    nx.draw(G,
    with_labels=True,
    node_color=[coloring[n] for n in G.nodes],
    cmap=plt.cm.tab10,
    node_size=3000,
    font_size=30,
    width=3
    )
    
    plt.show()

    H = linalg.hadamard(numCols) 

    row_for_colour = {c: H[c] for c in range(numColors)}
    print(row_for_colour)
    # create a dictionary which assigns a row to each node based on its colour
    row_for_node = {
        node: row_for_colour[coloring[node]]
        for node in G.nodes
    }
    print(row_for_node)

    walsh = np.zeros((couplings_matrix.shape[0], numCols), dtype=int)
    for node, row in row_for_node.items():
        if type(node)==int: walsh[node, :] = row
        else: 
            for i in node: walsh[i, :] = row

    print(" ########## Walsh is:", walsh)
    return walsh




'''In the simulator, I optimise the circuit (optimise_circuit), which follows section 3.3, allowing for visualisation of the effect of optimisation.
Following this I break down the CNOTs into its components (changeCXs), and then get the dictionary of layers (layers_from_circuit_regular).
Note that if the circuit scheduler is given no CNOTs, it can simply return the circuit ALAP; this is the use of the function circuitALAP_from_circuit.
 '''
def circuit_from_layers(qc, pulseLayersFromCircuit): # helper function for circuitALAP_from_circuit
    for layer in pulseLayersFromCircuit.values():
        for (gate, qubits, params) in layer:
            if gate.lower() == 'rx':
                qc.rx(params[0], qubits[0])
            elif gate.lower() == 'ry':
                qc.ry(params[0], qubits[0])
            elif gate.lower() == 'rz':
                qc.rz(params[0], qubits[0])
            elif gate.lower() == 'cx':
                qc.cx(qubits[0], qubits[1])
            elif gate.lower() == 'wait':
                qc.append(WaitGate(), [qubits[0], qubits[1]])
        qc.barrier()  # dashed line after each layer for visualisation

    return qc

def circuitALAP_from_circuit(n, qc): 
    '''Schedules gates as late as possible respecting the logical order of gates. Only runs when circuit has no cnots - ie the simple case.
    To do so, we walk backwards through the instructions, assigning instructions to the last layer possible on that qubit.'''
    next_free = [0] * n
    layers = []

    for instr, qargs, _ in reversed(qc.data): #reversed = walk backwards
        qubits = [qc.qubits.index(q) for q in qargs]
        # still build layers from index 0 up since I can't know yet how many there will be, but reverse at the end
        layer = max(next_free[q] for q in qubits)

        while len(layers) <= layer:
            layers.append([])

        params = instr.params if instr.params else None
        layers[layer].append((instr.name, qubits, params))

        for q in qubits:
            next_free[q] = layer + 1

    layers = layers[::-1]  # Reverse so layer 0 = earliest in time

    pulseLayersFromCircuit = {i: layer for i, layer in enumerate(layers)}
    qc_new = QuantumCircuit(n)
    qc_new = circuit_from_layers(qc_new, pulseLayersFromCircuit)

    return qc_new


def layers_from_circuit_regular(qc):
    """Function only used in simulator code, to change the final optimised circuit into layer format."""
    layers = []
    layer = []
    for instr, qargs, _ in qc.data: 
        qubits = [qc.qubits.index(q) for q in qargs]
        params = instr.params if instr.params else None
        if instr.name != "barrier":
            layer.append((instr.name, qubits, params))
        else:
            layers.append(layer)
            layer = []
    return {i: layer for i, layer in enumerate(layers)}

class WaitGate(Gate):
    def __init__(self):
        super().__init__("wait", 2, [])


def changeCXs(qc):
    """
    Given circuit qc, decompose CNOT gates into their components, creating 4 layers in the place of the cnot.
    Maintains pending_layers to deal with simultaneously playing cnots, handinling all cnots before irreversibly drawing a barrier
    """
    def flush(new_qc, pending_layers): # play the layers in the pending_layers on the new qc
        for idx, layer in enumerate(pending_layers):
            for gate, qs in layer:
                new_qc.append(gate, [new_qc.qubits[i] for i in qs])
            if idx != len(pending_layers)-1:
                new_qc.barrier()
    def split_cx(control, target): #from theory; CNOT definition
        return [
            (RYGate(np.pi/2), [target]),
            (WaitGate(), [control, target]),
            (RYGate(-np.pi/2), [target]),
            ((RZGate(np.pi/2), [control]),
            (RXGate(np.pi/2), [target])),
        ]
    new_qc = QuantumCircuit(*qc.qregs, *qc.cregs)
    pending_layers = []
    for inst, qargs, _ in qc.data:
        if inst.name == "cx":
            c = qc.find_bit(qargs[0]).index
            t = qc.find_bit(qargs[1]).index
            for i, x in enumerate(split_cx(c, t)):
                if len(pending_layers) <= i:
                    pending_layers.append([])
                if isinstance(x[0], Gate):
                    gate, qs = x
                    pending_layers[i].append((gate,qs))
                else:  # x is a tuple of tuples
                    for gate, qs in x:
                        pending_layers[i].append((gate,qs))            
        elif inst.name == "barrier":
            flush(new_qc, pending_layers)
            pending_layers = [] #reset pending layers
            new_qc.barrier()
        else:
            new_qc.append(inst, qargs) #can safely append in case of single cnot
    return new_qc


def optimise_circuit(qc, coupling_matrix):
    """
    This function optimises the circuit, ie CNOT layers minimised, single-qubit gates ALAP.
    
    First, it builds lists of cnots, single_gates, and cnot_layers. These lists store all information about the gate, such as its index on that particular qubit.
    The function's main contribution is building this cnot_layers variable, by following the step by step logic in section 3.3

    It then calls a helper function build_scheduled_circuit which interprets the lists, building the QuantumCircuit
    """
    
    n_qubits = qc.num_qubits
    
    # Extract gates by type and position on each qubit
    cnots = []  # (control, target, original_index, qubit_positions)
    single_gates = []  # (gate, qubit, original_index, qubit_position)
    
    qubit_position = [0] * n_qubits  # Used to track the current position on each qubit
    
    # unpack data from the qc
    for idx, (inst, qargs, cargs) in enumerate(qc.data):
        if inst.name == "cx":
            c = qc.find_bit(qargs[0]).index
            t = qc.find_bit(qargs[1]).index
            cnots.append((c, t, idx, (qubit_position[c], qubit_position[t])))
            qubit_position[c] += 1
            qubit_position[t] += 1
        else:
            q = qc.find_bit(qargs[0]).index
            single_gates.append((inst, q, idx, qubit_position[q], qargs, cargs))
            qubit_position[q] += 1
    
    if not cnots:
        # No CNOTs, just ALAP everything
        return circuitALAP_from_circuit(n_qubits,qc)
    
    # Phase 1: Form CNOT layers (backwards)
    cnot_layers = []
    unscheduled = set(range(len(cnots)))
    
    while unscheduled:
        # Find frontier: CNOTs with no unscheduled CNOTs after them on their qubits
        frontier = set()
        for i in unscheduled:
            c, t, _, (pos_c, pos_t) = cnots[i]
            is_frontier = True
            for j in unscheduled:
                if i == j:
                    continue
                c2, t2, _, (pos_c2, pos_t2) = cnots[j]
                # Check if j comes after i on any shared qubit
                if (c == c2 and pos_c2 > pos_c) or (c == t2 and pos_t2 > pos_c):
                    is_frontier = False
                    break
                if (t == c2 and pos_c2 > pos_t) or (t == t2 and pos_t2 > pos_t):
                    is_frontier = False
                    break
            if is_frontier:
                frontier.add(i)
        
        # Greedily pack frontier CNOTs into a layer
        layer = []
        used_qubits = set()
        print("frontier :", frontier)
        for i in frontier:
            c, t, _, _ = cnots[i]
            if c not in used_qubits and t not in used_qubits: # redundant check
                # Check if this CNOT can align with existing layer CNOTs
                can_add = True
                for j in layer:
                    if not can_cnots_align(cnots[i], cnots[j], cnots, unscheduled, coupling_matrix):
                        can_add = False
                        break
                
                if can_add:
                    layer.append(i)
                    used_qubits.add(c)
                    used_qubits.add(t)
        
        cnot_layers.append(layer)
        unscheduled -= set(layer)
    
    # Reverse layers since we built them backwards
    cnot_layers = cnot_layers[::-1]
    print("cnot_layers: ", cnot_layers)

    return build_scheduled_circuit(qc, cnots, cnot_layers, single_gates)


def can_cnots_align(cnot1, cnot2, all_cnots, unscheduled, coupling_matrix):
    """Check if two CNOTs can be in the same layer. This is a current safeguard as described in the conclusion: "As a current safeguard, two CNOT 
    operations may be scheduled together only if none of the qubits participating in one gate is coupled to any of the qubits participating in the other."""
    c1, t1, _, (pos_c1, pos_t1) = cnot1
    c2, t2, _, (pos_c2, pos_t2) = cnot2
    
    # Check all qubits involved
    qubits1 = {c1, t1}
    qubits2 = {c2, t2}
    shared_qubits = qubits1 & qubits2
    
    if shared_qubits:
        return False  # Another redundant check
    
    # Current safeguard as described in the conclusion: "As a current safeguard, two CNOT operations may be scheduled together only if 
    # none of the qubits participating in one gate is coupled to any of the qubits participating in the other."
    for q1 in qubits1:
        for q2 in qubits2:
            i, j = min(q1, q2), max(q1, q2) # due to upper triangularity of coupling_matrix
            if coupling_matrix[i][j] != 0: 
                return False
    return True


def schedule_gates_alap(gates_by_qubit):
    """
    Schedule gates ALAP (as late as possible) across layers. This function is used by build_scheduled_circuit to place single qubit gates ALAP around the cnot layers
    """
    if not gates_by_qubit:
        return []
    
    # Sort gates by position for each qubit
    for q in gates_by_qubit:
        gates_by_qubit[q].sort(key=lambda x: x[0])
    
    # Determine number of layers needed (max gates on any qubit)
    max_depth = max(len(gates_by_qubit[q]) for q in gates_by_qubit)
    
    # Build layers (ALAP - as late as possible)
    layers = [[] for _ in range(max_depth)]
    
    for q in gates_by_qubit:
        num_gates = len(gates_by_qubit[q])
        start_layer = max_depth - num_gates  # ALAP: start as late as possible
        
        for i, (pos, gate_data) in enumerate(gates_by_qubit[q]):
            layer_idx = start_layer + i
            layers[layer_idx].append(gate_data)
    
    return layers


def build_scheduled_circuit(qc, cnots, cnot_layers, single_gates):

    """
    This function builds the circuit as instructed by optimise_circuit. It loops through the cnot layers, adding single qubit gates in an ALAP fashion before
    a given cnot layer, then places the cnot layer, then moves on (see list in section 3.3).

    """

    
    # Create new circuit with same structure
    scheduled_qc = QuantumCircuit(qc.num_qubits)
    
    # Track which single gates have been scheduled
    scheduled_singles = set()
    
    # Process each CNOT layer
    for layer in cnot_layers:
        # Determine which qubits are used in this CNOT layer
        qubits_in_layer = set()
        for cnot_idx in layer:
            c, t, _, _ = cnots[cnot_idx]
            qubits_in_layer.add(c)
            qubits_in_layer.add(t)
        
        # Find single gates that come before this CNOT layer on these qubits
        gates_to_schedule = {q: [] for q in qubits_in_layer}
        
        for gate_data in single_gates:
            inst, q, _, pos, qargs, cargs = gate_data
            gate_idx = single_gates.index(gate_data)
            
            if gate_idx in scheduled_singles or q not in qubits_in_layer:
                continue
            
            # Check if this gate comes before any CNOT in current layer on this qubit
            for cnot_idx in layer:
                c, t, _, (pos_c, pos_t) = cnots[cnot_idx]
                if (q == c and pos < pos_c) or (q == t and pos < pos_t):
                    gates_to_schedule[q].append((pos, gate_data))
                    break
        
        # Schedule gates ALAP
        to_add_to_qc = schedule_gates_alap(gates_to_schedule)
        
        # Add single gate layers to circuit
        for layer_gates in to_add_to_qc:
            for gate_data in layer_gates:
                inst, q, _, pos, qargs, cargs = gate_data
                scheduled_qc.append(inst, qargs, cargs)
                gate_idx = single_gates.index(gate_data)
                scheduled_singles.add(gate_idx)
            scheduled_qc.barrier()
        
        # Add CNOT layer to circuit
        for cnot_idx in layer:
            c, t, _, _ = cnots[cnot_idx]
            scheduled_qc.cx(c, t)
        scheduled_qc.barrier()
    
    # Add remaining single gates ie after the last cnot layer (ALAP). Firstly, find all remaining:
    remaining_gates = {}
    for gate_data in single_gates:
        gate_idx = single_gates.index(gate_data)
        if gate_idx not in scheduled_singles:
            inst, q, _, pos, qargs, cargs = gate_data
            if q not in remaining_gates:
                remaining_gates[q] = []
            remaining_gates[q].append((pos, gate_data))
    
    # Schedule remaining gates ALAP:
    final_layers = schedule_gates_alap(remaining_gates)
    
    # Add final layers to circuit:
    for layer_gates in final_layers:
        for gate_data in layer_gates:
            inst, q, _, pos, qargs, cargs = gate_data
            scheduled_qc.append(inst, qargs, cargs)
        scheduled_qc.barrier()
    
    return scheduled_qc