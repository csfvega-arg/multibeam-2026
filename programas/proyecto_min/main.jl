# ========== main.jl ==========
module MyMiniProject

include("DSTBuffers.jl")
include("DSTOperations.jl")

using .DSTBuffers
using .DSTOperations

function run()
    buf = create_buffer(10)
    fill_with_sin!(buf)
    println("Datos:", buf.data)
end

end
