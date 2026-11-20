module Buffers

include("DSTBuffers.jl")
using .DSTBuffers #, .MathBuffers

export AppBuffers, initialize_buffers

struct AppBuffers
    dst::Vector{DSTBuffer}
end

function initialize_buffers(L::Int; nthreads=Threads.nthreads())
    AppBuffers(
        DSTBuffers.create_dst_buffers(L, nthreads) #,
       # MathBuffers.create_math_buffers(dims, nthreads)
    )
end

end
