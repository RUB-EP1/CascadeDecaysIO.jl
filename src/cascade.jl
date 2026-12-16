_backend(::CascadeDecay) = CascadeBackend()

function _build_model(doc, ::CascadeBackend, workspace, context)
    return LoadedModel(dict2instance(CascadeDecay, doc; workspace), dict2instance(CascadeSystem, doc), context)
end

function _model_sites(model::CascadeDecay)
    out = Pair{Site, Any}[]
    for (c, ch) in enumerate(model.chains)
        for (i, line) in enumerate(propagating_line_inds(ch))
            push!(out, Site(c, _line_address(ch.topology, line), :propagator) => ch.propagators[i])
        end
        for i in 1:nvertices(ch)
            push!(out, Site(c, _line_address(ch.topology, incoming_line_ind(ch.topology, i)), :formfactor) => ch.vertices[i].ff)
        end
    end
    return out
end
function _decay_document(model::CascadeDecay, system, context, emit)
    spins, _ = _cascade_spins_and_chains(model)
    sys = system isa SystemMasses ? CascadeSystem(spins, system) : system
    final_two_js(sys) == final_two_js(spins) && root_two_j(sys) == root_two_j(spins) || throw(ArgumentError("system spins disagree with model"))
    kin, _ = serializeToDict(sys; particle_labels = isempty(context.labels) ? nothing : context.labels)
    chains = Any[]
    for (c, ch) in enumerate(model.chains)
        props = Any[]; verts = Any[]
        for (i, line) in enumerate(propagating_line_inds(ch))
            node = _line_address(ch.topology, line)
            push!(props, Dict("node" => _json_node(node), "spin" => _spin_string(propagator_two_js(ch)[i]), "parametrization" => emit(Site(c, node, :propagator), ch.propagators[i])))
        end
        for i in 1:nvertices(ch)
            node = _line_address(ch.topology, incoming_line_ind(ch.topology, i))
            v, _ = serializeToDict(ch.vertices[i].h)
            v["node"] = _json_node(node);v["formfactor"] = emit(Site(c, node, :formfactor), ch.vertices[i].ff)
            push!(verts, v)
        end
        push!(chains, Dict("name" => model.names[c], "weight" => _complex_string(model.couplings[c]), "topology" => _json_topology(ch.topology), "propagators" => props, "vertices" => verts))
    end
    return Dict("kinematics" => kin, "chains" => chains, "reference_topology" => _json_topology(model.reference_topology))
end

_system_masses(system::CascadeSystem) = system.masses
_system_masses(system::SystemMasses) = system

"""
    resonance_rows(loaded)
    resonance_rows(model::CascadeDecay, context = ModelIOContext())

Resonances of a cascade model with the LS couplings in which they enter, for review.
Returns one named tuple per chain and propagator, so `DataFrame(resonance_rows(loaded))`
is a table.

- `chain`, `coupling`: name and coupling of the chain
- `resonance`: name of the propagator in the context, empty if it has none
- `node`: address of the propagator, as in `Site`
- `j`, `lineshape`: its spin and lineshape
- `production`, `decay`: `(L, S)` of the vertices where the propagator starts and ends, or
  the recoupling object if it is not `RecouplingLS`
- `production_ff`, `decay_ff`: form factors of these vertices
"""
resonance_rows(loaded::LoadedModel) = resonance_rows(loaded.model, loaded.context)

function resonance_rows(model::CascadeDecay, context::ModelIOContext = ModelIOContext())
    return [
        _resonance_row(model, context, c, i)
            for c in eachindex(model.chains) for i in eachindex(model.chains[c].propagators)
    ]
end

function _resonance_row(model, context, c, i)
    chain = model.chains[c]
    line = propagating_line_inds(chain)[i]
    node = _line_address(chain.topology, line)
    production = chain.vertices[produced_by(chain.topology, line)]
    decay = chain.vertices[consumed_by(chain.topology, line)]
    return (;
        chain = model.names[c],
        resonance = get(context.names, Site(c, node, :propagator), ""),
        node,
        j = _half(propagator_two_js(chain)[i]),
        production = _ls_or_recoupling(production.h),
        decay = _ls_or_recoupling(decay.h),
        lineshape = chain.propagators[i],
        production_ff = production.ff,
        decay_ff = decay.ff,
        coupling = model.couplings[c],
    )
end

_ls_or_recoupling(h::ThreeBodyDecays.RecouplingLS) = _half.(h.two_ls)
_ls_or_recoupling(h) = h
_half(two_x::Integer) = iseven(two_x) ? two_x ÷ 2 : two_x // 2
