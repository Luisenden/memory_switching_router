# Entanglement swapping simulation using QuantumSavory.
#
# This script models two client nodes that generate elementary Bell pairs
# with a router, move successful pairs from communication qubits into memory,
# perform a Bell-state measurement at the router, and log the resulting
# end-to-end client memory fidelity over simulated time.
#
# Important network layout used throughout this file:
#   net[1] = client 1 communication register
#   net[2] = router communication register
#   net[3] = client 2 communication register
#   net[4] = client 1 memory register
#   net[5] = router memory register
#   net[6] = client 2 memory register
#
# The code below is intentionally kept as a single executable script: global
# parameters are defined near the bottom, then prepare_sim() starts the
# listener processes and run(sim, 10.) advances the simulation.
# --- Package imports -------------------------------------------------------
# QuantumSavory supplies quantum registers, states, operations, tags, and the
# protocol helper used to generate entanglement between connected nodes.
using QuantumSavory
using QuantumSavory.ProtocolZoo: EntanglerProt, EntanglementCounterpart
using ConcurrentSim
using ResumableFunctions
using Graphs
using DataFrames
using Distributions: Geometric


# Return a noisy Bell-pair density matrix with the requested target fidelity.
function noisy_bell_state(target_fidelity::Float64=0.97)
    λ = (4 * target_fidelity - 1) / 3
    perfect_pair::StabilizerState = StabilizerState("XX ZZ")
    perfect_pair_dm = SProjector(perfect_pair)
    mixed_dm = MixedState(SProjector(perfect_pair))
    return λ * perfect_pair_dm + (1 - λ) * mixed_dm
end


# Bell-state-measurement / entanglement-swap function.
@resumable function bsm(sim, net, slot1, slot2, clientslot1, clientslot2)

    # slot1 and slot2 are router memory qubits, i.e. in net[5].
    # the corresponding router communication qubits are in net[2],

    comm1 = net[2][slot1.idx]
    comm2 = net[2][slot2.idx]

    if slot1.idx == slot2.idx
        error("Cannot perform Bell swap: slot1 and slot2 use the same router communication index $(slot1.idx).")
    end

    # Lock every qubit touched by this operation so no other concurrent
    # listener/process can mutate these registers until unlocked.
    @yield lock(slot1) & lock(slot2) & lock(clientslot1) & lock(clientslot2) & lock(comm1) & lock(comm2)

    # re-create the Bell pair on the two communication qubits -- they should already have been reset to Z1 in move_qubits(),

    # Prepare and entangle the two router communication qubits. The timeout
    # below samples how many local attempts were needed before success.
    apply!(comm1, H)
    rand(Geometric(local_success_prob))+1
    @yield timeout(sim, attempt_t*(rand(Geometric(local_success_prob))+1)) # mimic a probaibilistic entanglement generation attempt with a random number of attempts until success, each taking attempt_t time
    apply!([comm1, comm2], CNOT)

    @yield timeout(sim, gate_time) # CNOT takes gate_time
    apply!([slot1, comm1], CNOT)
    apply!(slot1, H)

    # Measure the first router memory/communication pair and remove those
    # measured qubits from the simulated quantum state.
    res_slot1 = project_traceout!(slot1, σᶻ)
    res_comm1 = project_traceout!(comm1, σᶻ)

    # Teleportation corrections onto comm2.
    res_slot1 == 2 && apply!(comm2, σᶻ)
    res_comm1 == 2 && apply!(comm2, σˣ)

    @yield timeout(sim, gate_time)
    apply!([comm2, slot2], CNOT)
    apply!(comm2, H)

    # Complete the second half of the Bell-state measurement and use the
    # outcomes to correct the remote client memory qubits.
    res_comm2 = project_traceout!(comm2, σᶻ)
    res_slot2 = project_traceout!(slot2, σᶻ)

    # Final Pauli corrections on the two client memory qubits.
    res_comm2 == 2 && apply!(clientslot1, σᶻ)
    res_slot2 == 2 && apply!(clientslot2, σˣ)

    unlock(comm2)
    unlock(comm1)
    unlock(clientslot2)
    unlock(clientslot1)
    unlock(slot2)
    unlock(slot1)

    @debug "performed bsm between memory slots $(slot1.idx) and $(slot2.idx)"
end


# Listener for router-memory tags indicating that both elementary links have
# been moved into memory. It waits for one moved link from client 1 and one
# from client 2, then calls bsm(), measures the resulting fidelity, resets used
# slots, and appends a row to the log dataframe.
@resumable function swap_listener(sim, net)
    # These flags let the listener remember that one side is ready while it
    # waits for the matching link from the other client.
    have_client1 = false
    have_client2 = false

    while true
        while true
            if !have_client1
                # Look for a moved router-memory tag corresponding to client 1
                # memory register net[4]. querydelete! consumes the tag.
                swap_msg_client1 = querydelete!(net[5], :moved, 4, ❓; filo=false)
                isnothing(swap_msg_client1) && break
                have_client1 = true
            end

            if !have_client2
                # Look for a moved router-memory tag corresponding to client 2
                # memory register net[6].
                swap_msg_client2 = querydelete!(net[5], :moved, 6, ❓; filo=false)
                isnothing(swap_msg_client2) && break
                have_client2 = true
            end

            @debug "Received swap message for client 1: $swap_msg_client1, client 2: $swap_msg_client2"

            # Decode the tag payloads to recover the client memory slots and
            # the matching communication slots used by the completed links.
            client1_mem_slot = net[swap_msg_client1[3][2]][swap_msg_client1[3][3]]
            client2_mem_slot = net[swap_msg_client2[3][2]][swap_msg_client2[3][3]]

            client1_comm_slot = net[swap_msg_client1[3][2]-3][swap_msg_client1[3][3]]
            client2_comm_slot = net[swap_msg_client2[3][2]-3][swap_msg_client2[3][3]]

            @yield @process bsm(sim, net, swap_msg_client1[1], swap_msg_client2[1], client1_mem_slot, client2_mem_slot)

            @yield lock(client1_mem_slot) & lock(client2_mem_slot) & lock(client1_comm_slot) & lock(client2_comm_slot)

            # Fidelity of the two client memory qubits with an ideal Bell state;
            fidelity = observable(
                [client1_mem_slot, client2_mem_slot],
                noisy_bell_state(1.0),
            )

            # Measure/trace out used qubits so those slots can be reused
            project_traceout!(client1_mem_slot, σᶻ)
            project_traceout!(client2_mem_slot, σᶻ)
            project_traceout!(client1_comm_slot, σᶻ)
            project_traceout!(client2_comm_slot, σᶻ)
            unlock(client1_mem_slot)
            unlock(client2_mem_slot)
            unlock(client1_comm_slot)
            unlock(client2_comm_slot)

            # Store one observation: the fidelity achieved and the simulated time
            append!(
                logger_df,
                DataFrame(
                    Fidelity = [fidelity],
                    generation_time = [now(sim)],
                ),
            )

            have_client1 = false
            have_client2 = false
        end

        # Sleep until router memory receives a new tag, then try again.
        @yield onchange_tag(net[5])
    end
end


# Move a generated elementary link from communication registers into memory registers. 
@resumable function move_qubits(sim, net, entanglermessage)

    from_router_slot = entanglermessage[1]
    to_router_slot = net[5][from_router_slot.idx]

    from_client_slot = net[entanglermessage[3][2]][entanglermessage[3][3]]
    to_client_slot = net[entanglermessage[3][2]+3][entanglermessage[3][3]]

    # Lock both communication slots and new memory slots during the move.
    @yield lock(from_router_slot) & lock(to_router_slot) & lock(from_client_slot) & lock(to_client_slot)
    # Move the router-side qubit state from communication into memory using
    # CNOT, measurement, and a conditional Pauli correction.
    initialize!(to_router_slot, X1)
    @yield timeout(sim, gate_time)
    apply!([to_router_slot, from_router_slot], CNOT)
    res = project_traceout!(from_router_slot, σᶻ)
    res == 2 && apply!(to_router_slot, σˣ)
    # Tag the router memory slot so swap_listener can detect that this side
    # is ready for a later Bell-state measurement.
    tag_info = Tag(:moved, entanglermessage[3][2]+3, entanglermessage[3][3])
    tag!(to_router_slot, tag_info)

    # Move the client-side qubit into the corresponding client memory slot.
    initialize!(to_client_slot, X1)
    @yield timeout(sim, gate_time)
    apply!([to_client_slot, from_client_slot], CNOT)
    res = project_traceout!(from_client_slot, σᶻ)
    res == 2 && apply!(to_client_slot, σˣ)

    # Reset the communication slots after the state has been moved away.
    initialize!(from_router_slot, Z1) 
    initialize!(from_client_slot, Z1) 

    unlock(from_client_slot)
    unlock(to_client_slot)
    unlock(from_router_slot)
    unlock(to_router_slot)

    @debug "moving done: tag info on $(to_router_slot): $tag_info"
end


# Router communication listener. Whenever the router communication register
# receives an EntanglementCounterpart tag, this listener starts move_qubits()
# to transfer the completed elementary link into memory.
@resumable function rout_listener(sim, net)

    router_comm = net[2]

    while true
        @yield onchange_tag(router_comm)
        while true
            # Consume one completed-link message at a time. assigned=true
            # restricts the search to currently assigned qubits.
            msg = querydelete!(router_comm, EntanglementCounterpart, ❓, ❓; assigned=true, filo = false )
            
            isnothing(msg) && break

            @debug "Received message at router from slot $(msg[1].idx): $(msg)"
            @process move_qubits(sim, net, msg)
        end
    end
end


# Slot-aware entanglement-generation loop. This version explicitly scans all
# m slots for each client and starts one-shot EntanglerProt attempts on the
# free slots. It alternates between generating a link to client 1 and a link
# to client 2.
@resumable function entangler(sim, net, m)
    while true
        while true
            # Build a batch of entangler protocol instances for all currently
            # free client-1 communication slots.
            entanglers = EntanglerProt[]
            for i in 1:m
                # Skip occupied communication slots.
                isassigned(net[1][i]) && continue
                entangler = EntanglerProt(
                    sim=sim, net=net, nodeA=2, # choose the router slot arbitrarily
                    nodeB=1, chooseB = i, # fix the client slot
                    pairstate=noisy_bell_state(F_Bell),
                    success_prob = link_success_prob, rounds = 1, attempts = 1, attempt_time = attempt_t,
                    retry_lock_time = attempt_t, local_busy_time_post = 0.0
                )
                push!(entanglers, entangler)
            end
            !isempty(entanglers) && @yield reduce(&, [@process entangler() for entangler in entanglers]) # when there is no free slot available the entangler does not return! TODO: fix that!
            
            msgs = []
            while true
                # Several links may finish in the same batch, so drain all
                # matching client-1 tags before moving on.
                msg = querydelete!(net[1], EntanglementCounterpart, ❓, ❓; assigned=true, filo = false )
                isnothing(msg) && break
                push!(msgs, msg)
            end
            if !isempty(msgs)
                @info "received message at entangler for client 1: $(msgs) at sim time: $(now(sim))"
                break
            end
        end

        while true
            entanglers = EntanglerProt[]
            for i in 1:m
                # Skip occupied  communication slots.
                isassigned(net[3][i]) && continue
                entangler = EntanglerProt(
                    sim=sim, net=net, nodeA=2, # choose the router slot arbitrarily
                    nodeB=3, chooseB = i, # fix the client slot
                    pairstate=noisy_bell_state(F_Bell),
                    success_prob = link_success_prob, rounds = 1, attempts = 1, attempt_time = attempt_t,
                    retry_lock_time = attempt_t, local_busy_time_post = 0.0
                )
                push!(entanglers, entangler)
            end
            !isempty(entanglers) && @yield reduce(&, [@process entangler() for entangler in entanglers])
            
            msgs = []
            while true
                msg = querydelete!(net[3], EntanglementCounterpart, ❓, ❓; assigned=true, filo = false )
                isnothing(msg) && break
                push!(msgs, msg)
            end
            if !isempty(msgs)
                @info "received message at entangler for client 3: $(msgs) at sim time: $(now(sim))"
                break
            end
        end
    end
end


# Approximate entanglement-generation loop currently used by prepare_sim().
# Unlike entangler(), this starts two sequential continuously retrying EntanglerProt
# processes, one for each client, and lets the protocol choose among free slots.
@resumable function entangler_approx(sim, net)
    while true
        entangler1 = EntanglerProt(
            sim=sim, net=net, nodeA=2, # choose the router slot arbitrarily
            nodeB=1, # choose the client slot arbitrarily
            pairstate=noisy_bell_state(F_Bell),
            success_prob = link_success_prob, rounds = 1, attempts = -1, attempt_time = attempt_t,
            retry_lock_time = attempt_t, local_busy_time_post = 0.0
        )
        entangler2 = EntanglerProt(
            sim=sim, net=net, nodeA=2, # choose the router slot arbitrarily
            nodeB=3, # choose the client slot arbitrarily
            pairstate=noisy_bell_state(F_Bell),
            success_prob = link_success_prob, rounds = 1, attempts = -1, attempt_time = attempt_t,
            retry_lock_time = attempt_t, local_busy_time_post = 0.0
        )

        @yield @process entangler1()
        @yield @process entangler2()
    end
end

# A third option for entangling is both clients run in parallel continuously retrying to generate one Bell pair at a time between any two free slots.
@resumable function entangler_parallel(sim, net)
    entangler1 = EntanglerProt(
        sim=sim, net=net, nodeA=2, # choose the router slot arbitrarily
        nodeB=1, # choose the client slot arbitrarily
        pairstate=noisy_bell_state(F_Bell),
        success_prob = link_success_prob, rounds = -1, attempts = -1, attempt_time = attempt_t,
        retry_lock_time = attempt_t, local_busy_time_post = 0.0
    )

    entangler2 = EntanglerProt(
        sim=sim, net=net, nodeA=2, # choose the router slot arbitrarily
        nodeB=3, # choose the client slot arbitrarily
        pairstate=noisy_bell_state(F_Bell),
        success_prob = link_success_prob, rounds = -1, attempts = -1, attempt_time = attempt_t,
        retry_lock_time = attempt_t, local_busy_time_post = 0.0
    )
    @process entangler1()
    @process entangler2()
end


# Construct the six-register network, attach concurrent listener processes,
# and return the simulation/time tracker.
function prepare_sim()

    # define the network
    # Create one qubit object per slot. The same slot count m is used for
    # every communication and memory register in this model.
    qubits = [Qubit() for _ in 1:m]
    states_representations = [states_representation for _ in 1:m]
    memory_noises = [noise_model_memory for _ in 1:m]
    comm_noises = [noise_model_comm for _ in 1:m]

    # Each physical node is represented as two registers: communication first,
    # memory second. Communication and memory can use different noise models.
    router = [Register(qubits, states_representations, comm_noises), Register(qubits, states_representations, memory_noises)] 
    client1 = [Register(qubits, states_representations, comm_noises), Register(qubits, states_representations, memory_noises)] 
    client2 = [Register(qubits, states_representations, comm_noises), Register(qubits, states_representations, memory_noises)] 

    # RegisterNet follows a six-node path matching the net[1]...net[6]
    # layout documented at the top of this file.
    graph = path_graph(6)
    net = RegisterNet(graph, [client1[1], router[1], client2[1], client1[2], router[2], client2[2]])
    sim = get_time_tracker(net)

    # Start the background processes that react to tags and generate links.
    @process swap_listener(sim, net)
    @process rout_listener(sim, net)
    @process entangler_approx(sim, net)


    return sim
end


# --- Simulation parameters -------------------------------------------------
# Adjust these constants to run different experiments. They are globals used
# by the resumable processes above.
##
m = 128 # number of sites per node/router
F_Bell = 1.0 # target fidelity for the bell pairs generated by the entangler
attempt_t = 1e-6 # ms
gate_time = 1e-6 # ms
link_success_prob = 1e-5 # success probability for the entanglement generation attempts
local_success_prob = 100*link_success_prob # success probability for the local operations in the entangler protocol
states_representation = QuantumOpticsRepr()
coherence_time = 1.0 # s
noise_model_memory = Depolarization(coherence_time)
noise_model_comm = Depolarization(coherence_time)


# logger_df accumulates one row per successful end-to-end entangled pair.
logger_df = DataFrame(Fidelity = Float64[], generation_time = Float64[])


# Build and run the simulation. The argument to run() is simulated time, while
# @elapsed records the actual wall-clock time spent computing it.
sim = prepare_sim()
runtime = 10.0 # seconds 
t_wallclock = @elapsed run(sim, runtime)



# Add experiment metadata to every logged observation so the CSV is
# self-describing when compared across different parameter settings.
logger_df[!, :m] .= m
logger_df[!, :F_Bell] .= F_Bell
logger_df[!, :attempt_t] .= attempt_t
logger_df[!, :gate_time] .= gate_time
logger_df[!, :link_success_prob] .= link_success_prob
logger_df[!, :local_success_prob] .= local_success_prob
logger_df[!, :noise_model_memory] .= string(noise_model_memory)
logger_df[!, :noise_model_comm] .= string(noise_model_comm)
logger_df[!, :t_wallclock] .= t_wallclock

@show logger_df
##

# --- Save results ----------------------------------------------------------
using CSV
# Cumulative average fidelity after each produced pair.
logger_df[!, :avg_fidelity] = cumsum(logger_df[!, :Fidelity]) ./ (1:nrow(logger_df))
# CSV.write("entangler_simulation_data.csv", logger_df)
CSV.write("entangler_simulation_data_m=$(m)_approx.csv", logger_df)

# --- Plot results ----------------------------------------------------------
# This section reloads the generated CSV and plots cumulative average
# fidelity as a function of simulated generation time.
using Plots
using Plots.PlotMeasures: mm
using LaTeXStrings  
using StatsPlots

# The filename here should match the CSV.write output above when m changes.
logger_df10 = CSV.read("entangler_simulation_data_m=128_approx.csv", DataFrame)
#logger_df128 = CSV.read("entangler_simulation_data_m=128.csv", DataFrame)

@df logger_df10 scatter(:generation_time, :avg_fidelity, xlabel = "Generation time (s)", 
    ylabel = "Cumulative average fidelity", 
    title = "m=$(m), link success prob: $(link_success_prob), F_Bell: $(F_Bell), gate time: $(gate_time)s, attempt time: $(attempt_t)s, coherence time: $(coherence_time)s", 
    label = "average fidelity up to that point for m=10", 
    legend=:topright,
    titlefontsize = 7,
    # ylims = (0.0, 1.1),
    )

# @df logger_df128 scatter!(:generation_time, :avg_fidelity, xlabel = "Generation time (s)", 
#     ylabel = "Cumulative average fidelity", 
#     title = "m=$(m), link success prob: $(link_success_prob), F_Bell: $(F_Bell), gate time: $(gate_time)s, attempt time: $(attempt_t)s, coherence time: $(coherence_time)s", 
#     label = "average fidelity up to that point for m=128", 
#     legend=:topright,
#     titlefontsize = 7,
#     # ylims = (0.0, 1.1),
#     )