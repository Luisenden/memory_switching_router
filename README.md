The script models two client nodes connected through a router. Elementary Bell pairs are generated between each client and the router, moved from communication qubits into memory qubits, swapped at the router with a Bell-state measurement, and logged as end-to-end client-client fidelity observations.

### How to run
Install Julia `>=1.11.4` and trun

```bash
julia entangler.jl
```

## Main parameters

The main experiment settings are defined near the bottom of the Julia file:

```julia
m = 128
F_Bell = 1.0
attempt_t = 1e-6
gate_time = 1e-6
link_success_prob = 1e-5
local_success_prob = 100*link_success_prob
coherence_time = 1.0
```


## Entangler variants

The script includes three ways to generate the elementary links between the router and the two clients.

### `entangler(sim, net, m)`: slot-based sequential entangler

This version explicitly scans the available communication slots and creates a batch of one-shot `EntanglerProt` processes for every free client slot.

For client 1, it checks `net[1][i]` for each slot `i`; for client 2, it checks `net[3][i]`. When a slot is free, the function starts an `EntanglerProt` with `chooseB = i`, so the client-side slot is fixed. The router side is left flexible with `nodeA = 2`, allowing the router to assign an available communication slot.

The function first tries to obtain at least one successful link for client 1, drains any successful link messages, and then repeats the same logic for client 2. This makes the slot assignment explicit and is the closer match to a sequential router-memory reassignment protocol: successful communication links are later moved into router memory, tagged as `:moved`, and consumed by `swap_listener` in FIFO order.

In short, use this version when you want to study slot-by-slot behavior, memory reassignment, queueing, and how links are paired for swapping.

### `entangler_approx(sim, net)`: continuously retrying approximate entangler

This is the version currently started in `prepare_sim()`.

Instead of scanning and fixing each client slot manually, it starts two sequential long-running `EntanglerProt` processes:

- one between the router communication register `net[2]` and client 1 communication register `net[1]`;
- one between the router communication register `net[2]` and client 2 communication register `net[3]`.

Both use `attempts = -1`, meaning the protocol keeps retrying until it succeeds, and neither call fixes a specific client slot with `chooseB`. Slot choice is therefore delegated to `EntanglerProt`/QuantumSavory rather than being controlled explicitly by the outer loop.

This version is simpler and useful as an approximate baseline, but it is less explicit about which slot is chosen at each attempt. The output filename currently includes `_approx` to reflect that this is the active generation mode.

### `entangler_parallel(sim, net)`: parallel continuous entangler 

Unlike the sequential reassignment entangler, this version does not first wait for one client-side link to succeed before starting the other side. Instead, both protocols run concurrently.

>Note that the slot-based entangler spawns up to `m` number of protocols in parallel and has to be checked after each round. While the other two entanglers are asynchronous, the former is round-based and therefore creates up to `m x runtime/attempt_t` events to be handled, while the other two only create up to `link_success_prob x runtime/attempt_t`.

## Output

The script writes a CSV file such as:

```text
entangler_simulation_data_m=128_approx.csv
```

It logs the generated pair fidelity, simulated generation time, run parameters, and cumulative average fidelity.

## Simulation structure

The network uses six registers:

```text
net[1] = client 1 communication register
net[2] = router communication register
net[3] = client 2 communication register
net[4] = client 1 memory register
net[5] = router memory register
net[6] = client 2 memory register
```

with `m` slots holding qubits each.

The main process flow is:

1. Generate elementary links between the router and each client.
2. Move successful links from communication registers into memory registers.
3. Wait until both client-side links are ready.
4. Perform a Bell-state measurement at the router.
5. Apply Pauli corrections.
6. Log the final end-to-end fidelity.

## Notes
Note that the 