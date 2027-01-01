### PRETTY PRINTING ###

Base.show(io::IO, ::ProductRule) = print(io, "ProductRule()")
Base.show(io::IO, w::Weighted) = print(io, "Weighted(", w.w, ")")
Base.show(io::IO, ::Reject) = print(io, "Reject()")

function Base.show(io::IO, s::StateSlots)
    return print(io, "StateSlots(", length(s.U), ", ", length(s.X), ", ", length(s.P), ")")
end

function _plural(n, word)
    return string(n, " ", word, n == 1 ? "" : "s")
end

function Base.show(io::IO, ::MIME"text/plain", s::StateSlots)
    nfields, dim, nparams = length(s.U), length(s.X), length(s.P)
    println(
        io, "StateSlots: ", _plural(nfields, "field"), ", ", dim, "D, ",
        _plural(nparams, "parameter")
    )
    for (name, v) in (:U => s.U, :G => s.G, :Ud => s.Ud, :H => s.H, :X => s.X, :N => s.N, :P => s.P)
        isempty(v) && continue
        print(io, "  ", name, ": ")
        join(io, v, " ")
        println(io)
    end
    return print(io, "  T: ", s.T)
end

function Base.show(io::IO, b::EssentialBC)
    return print(io, "EssentialBC(", b.piece, "; field = ", b.field, ", g = ", b.g, ")")
end

function Base.show(io::IO, b::NaturalBC)
    return print(io, "NaturalBC(", b.piece, "; eq = ", b.eq, ", Φ = ", b.Φ, ")")
end

function Base.show(io::IO, b::PeriodicBC)
    return print(
        io, "PeriodicBC(", b.master, ", ", b.mirror, "; field = ", b.field, ", shift = ", b.shift, ")"
    )
end

function Base.show(io::IO, a::StrongFormAnalysis{K}) where {K}
    return print(
        io, "StrongFormAnalysis{", K, "}(", _plural(a.nfields, "field"), ", ", a.dim, "D, ",
        _plural(length(a.strong), "equation"), ")"
    )
end

function Base.show(io::IO, ::MIME"text/plain", a::StrongFormAnalysis{K}) where {K}
    neq = length(a.strong)
    print(
        io, "StrongFormAnalysis{", K, "}: ", _plural(a.nfields, "field"), ", ", a.dim, "D, ",
        _plural(neq, "equation")
    )
    limit = get(io, :limit, false)::Bool
    nshown = limit ? min(neq, 4) : neq
    for e in 1:nshown
        print(io, "\n  strong[", e, "] = ", a.strong[e])
        print(io, "\n    mass      = ", a.mass[e])
        print(io, "\n    flux      = ")
        join(io, a.flux[e], ", ")
        print(io, "\n    remainder = ", a.remainder[e])
        print(io, "\n    conormal  = ")
        join(io, a.conormal[e], ", ")
    end
    nshown < neq && print(io, "\n  ⋮ (", _plural(neq - nshown, "more equation"), ")")
    isempty(a.essential) || print(io, "\n  essential: ", _plural(length(a.essential), "condition"))
    isempty(a.natural) || print(io, "\n  natural:   ", _plural(length(a.natural), "condition"))
    isempty(a.periodic) || print(io, "\n  periodic:  ", _plural(length(a.periodic), "condition"))
    return nothing
end
