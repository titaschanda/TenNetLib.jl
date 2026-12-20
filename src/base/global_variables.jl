
#################################################################################

"""
    const _Float64_threshold = Ref{Float64}(1e-15)

Holds threshold for floating point calculations. In most cases, any number below this will be
treated as zero. E.g., in `cutoff`.
"""
const _Float64_threshold = Ref{Float64}(1e-15)

"""
    function Float64_threshold()
    function Float64_threshold(threshold::Float64)

Returns threshold for floating point calculations. In most cases, any number below this will be
treated as zero. E.g., in `cutoff`. Default: `1e-15`.

Optionally, change the threshold as per the input `threshold`.
"""
Float64_threshold() = _Float64_threshold[]

function Float64_threshold(threshold::Float64)
    _Float64_threshold[] = threshold
    return _Float64_threshold[]
end

#################################################################################

"""
    const _using_threaded_loop = Ref{Bool}(false)

Holds the condition whether to use threaded loop.
"""
const _using_threaded_loop = Ref{Bool}(false)

"""
    function using_threaded_loop()
    function using_threaded_loop(condition::Bool)

Returns the condition whether to use threaded loop in inbuilt TenNetLib.jl functions.

Optionally, change the condition as per the input `condition`.
"""
using_threaded_loop() = _using_threaded_loop[]

function using_threaded_loop(condition::Bool)
    _using_threaded_loop[] = condition
    return _using_threaded_loop[]
end

#################################################################################

"""
    macro threaded_loop(code)

Conditional threaded loop by `Threads.@threads`. If `using_threaded_loop()` returns true,
performs parallel loop, otherwise performs serial loop.

Note: All other forms of parallelization are switched off inside the loop body, if
parallel loop is being executed.

#### Example:
    total = Ref(0.0)
    lk = ReentrantLock()
    @threaded_loop for ii = 1 : 100
        x = sqrt(ii)
        lock(lk) do
            total[] += x
        end
    end
"""
macro threaded_loop(code)
    return quote
        if using_threaded_loop() && Threads.nthreads() > 1

            blas_nthreads = BLAS.get_num_threads()
            using_threaded_bsp = ITensors.using_threaded_blocksparse()
            strd_nthreads = ITensors.Strided.get_num_threads()

            try
                blas_nthreads > 1 && BLAS.set_num_threads(1)
                using_threaded_bsp && ITensors.disable_threaded_blocksparse()
                strd_nthreads > 1 && ITensors.Strided.set_num_threads(1)
                
                $(esc(:(Base.Threads.@threads $code)))
            finally
                # Restore the settings even if the loop throws an error
                blas_nthreads > 1 && BLAS.set_num_threads(blas_nthreads)
                using_threaded_bsp && ITensors.enable_threaded_blocksparse()
                strd_nthreads > 1 && ITensors.Strided.set_num_threads(strd_nthreads)
            end
        else
            $(esc(code))
        end
    end
end

#################################################################################
