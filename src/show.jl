### PRETTY PRINTING ###

function Base.show(io::IO, b::LowerBoundary)
    return print(io, "LowerBoundary(", b.u, ", ", b.x, ", ", b.eq, "; order = ", b.order, ")")
end

function Base.show(io::IO, b::UpperBoundary)
    return print(io, "UpperBoundary(", b.u, ", ", b.x, ", ", b.eq, "; order = ", b.order, ")")
end

function Base.show(io::IO, b::InterfaceBoundary)
    return print(io, "InterfaceBoundary(", b.u, ", ", b.u2, ", ", b.x, ", ", b.x2, ", ", b.eq, ")")
end

function Base.show(io::IO, b::HigherOrderInterfaceBoundary)
    return print(
        io, "HigherOrderInterfaceBoundary(", b.u, ", ", b.u2, ", ", b.x, ", ", b.x2, ", ", b.eq,
        "; order = ", b.order, ")"
    )
end

function Base.show(io::IO, b::PieceBoundary)
    return print(io, "PieceBoundary(", b.u, ", ", b.piece, ", ", b.eq, "; ", b.kind, ", order = ", b.order, ")")
end

Base.show(io::IO, ::Essential) = print(io, "Essential()")
Base.show(io::IO, ::Natural) = print(io, "Natural()")
Base.show(io::IO, ::Robin) = print(io, "Robin()")

Base.show(io::IO, c::Free) = print(io, "Free(", c.iv, ")")
Base.show(io::IO, c::BoxFace) = print(io, "BoxFace(", c.iv, ", :", c.side, ")")
Base.show(io::IO, c::Piece) = print(io, "Piece(", c.piece, ")")
Base.show(io::IO, ::Interior) = print(io, "Interior()")

function Base.show(io::IO, c::ConditionClass)
    return print(io, "ConditionClass(:", c.kind, ", ", c.locations, ")")
end
