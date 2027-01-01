struct Periodic end

"Outer states that do not change, for solutions whose waves do not reach the ends of the domain."
struct FixedStates{T}
    left::T
    right::T
end

# Value of an element quantity left or right of element e, where `outside` holds beyond a fixed end.
@inline left_of(values, e, dg, outside) = e > 1 ? values[e-1] : dg.boundary isa Periodic ? values[dg.elements] : outside
@inline right_of(values, e, dg, outside) = e < dg.elements ? values[e+1] : dg.boundary isa Periodic ? values[1] : outside

# Solution on the other side of the left and right face of element e.
@inline function left_neighbour(u, e, dg)
    e > 1 && return u[end, e-1]
    return dg.boundary isa Periodic ? u[end, end] : dg.boundary.left
end
@inline function right_neighbour(u, e, dg)
    e < dg.elements && return u[1, e+1]
    return dg.boundary isa Periodic ? u[1, 1] : dg.boundary.right
end
