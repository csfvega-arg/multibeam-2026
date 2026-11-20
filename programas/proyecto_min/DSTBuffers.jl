# ========== DSTBuffers.jl ==========
module DSTBuffers

export DSTBuffer, create_buffer

mutable struct DSTBuffer
    data::Vector{Float64}
    temp::Vector{Float64}
end

function create_buffer(N::Int)
    DSTBuffer(zeros(N), similar(zeros(N)))
end

end