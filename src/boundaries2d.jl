# Boundary conditions in two dimensions. Every one of them is a state on the outer side of the face,
# handed to the numerical flux. States at a boundary are turned, so that their second component is
# the momentum normal to it. `x` holds both coordinates of the point.

"Reflecting wall, as if the mirrored solution continued behind it."
struct Wall end

"Outer state `state(x, y, t)`."
struct Prescribed{F}
    state::F
end

"One condition for coordinates along the boundary smaller than `position`, another one beyond."
struct Joined{A,B}
    position::Float64
    before::A
    after::B
end

mirror(u) = SVector(u[1], -u[2], u[3], u[4])

outer_state(::Wall, inside, x, t, direction) = mirror(inside)
outer_state(boundary::Prescribed, inside, x, t, direction) = turn(direction, boundary.state(x[1], x[2], t))

# What the artificial viscosity sees outside. The mirrored solution has the mirrored derivatives, with
# the opposite sign because they are taken normal to the wall. Nothing diffuses through a boundary with
# a prescribed state, as in one dimension.
outer_value(::Wall, inside, x, direction) = mirror(inside)
outer_value(::Prescribed, inside, x, direction) = inside
outer_viscous_flux(::Wall, inside, x, direction) = -mirror(inside)
outer_viscous_flux(::Prescribed, inside, x, direction) = -inside

for outer in (:outer_state, :outer_value, :outer_viscous_flux)
    @eval $outer(boundary::Joined, inside, x, rest...) =
        x[3-dimension(last(rest))] < boundary.position ? $outer(boundary.before, inside, x, rest...) : $outer(boundary.after, inside, x, rest...)
end

dimension(::Val{D}) where {D} = D
