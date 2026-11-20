# ========== DSTOperations.jl ==========
module DSTOperations

using ..DSTBuffers: DSTBuffer
export fill_with_sin!

function fill_with_sin!(buf::DSTBuffer)
    for i in eachindex(buf.data)
        buf.data[i] = sin(i)
    end
end

end