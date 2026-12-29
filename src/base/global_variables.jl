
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

Returns the threshold below which a floating-point number is treated as zero, e.g., the
default `cutoff` (default `1e-15`). `Float64_threshold(threshold)` sets a new value. The
tolerances at the level of rounding errors are multiples of it and change with it (e.g.,
`100 * Float64_threshold()`, below which a noise counts as zero); larger tolerances, such as
`solver_tol`, are fixed numbers.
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

Returns whether the built-in functions loop over terms in parallel threads (default
`false`). `using_threaded_loop(true)` switches it on.
"""
using_threaded_loop() = _using_threaded_loop[]

function using_threaded_loop(condition::Bool)
    _using_threaded_loop[] = condition
    return _using_threaded_loop[]
end

#################################################################################

"""
    macro threaded_loop(code)

Runs the loop with `Threads.@threads` if `using_threaded_loop()` is `true`, and serially
otherwise. Inside a threaded loop, BLAS, Strided and block-sparse threading are switched off.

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
