# Function barrier taking the minimum of `n` warmed `@allocated` readings.
# A single reading can pick up a stray runtime or cross-thread allocation; the
# initial call warms compilation before the measured readings begin. Positional
# `n` avoids collisions with keyword arguments forwarded to `f`.
function min_allocated(n::Int, f::F, args...; kw...) where {F}
    f(args...; kw...)
    bytes = typemax(Int)
    for _ in 1:n
        bytes = min(bytes, @allocated f(args...; kw...))
    end
    return bytes
end
min_allocated(f::F, args...; kw...) where {F} = min_allocated(5, f, args...; kw...)
