using .Buffers, .DSTOperations

const app_buffers = Buffers.initialize_buffers(128, (100,100))

function pipeline_compleja(data)
    Threads.@threads for i in eachindex(data)
        tid = Threads.threadid()
        DSTOperations.dst_transform!(
            data[i].A, 
            data[i].B, 
            app_buffers.dst[tid]
        )
        MathOperations.math_operation!(
            data[i].C,
            data[i].D,
            app_buffers.math[tid]
        )
    end
end