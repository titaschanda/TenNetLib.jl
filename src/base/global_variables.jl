
#################################################################################

# The threshold below which a floating-point number is treated as zero (`Float64_threshold`)
const _Float64_threshold = Ref{Float64}(1e-15)

"""
    function Float64_threshold()
    function Float64_threshold(threshold::Float64)

Returns the threshold below which a floating-point number is treated as zero, `1e-15` by
default. `Float64_threshold(threshold)` sets a new value for the rest of the session and
returns it.

The threshold is the default `cutoff` of most truncations. The terms of an `OpStrings` whose
coefficient is below it in absolute value are dropped. The tolerances at the level of
rounding errors are multiples of the threshold and change with it: for example, a noise
below `100 * Float64_threshold()` counts as no noise. Larger tolerances, such as
`solver_tol`, are fixed numbers.

#### Example:
    # a larger threshold, for the rest of the session
    Float64_threshold(1e-14)
"""
Float64_threshold() = _Float64_threshold[]

function Float64_threshold(threshold::Float64)
    _Float64_threshold[] = threshold
    return _Float64_threshold[]
end

#################################################################################

# Whether the loops over the terms of a Hamiltonian run in threads (`using_threaded_loop`)
const _using_threaded_loop = Ref{Bool}(false)

"""
    function using_threaded_loop()
    function using_threaded_loop(condition::Bool)

Returns whether the threaded loops of the library run in parallel threads, by default
`false`. `using_threaded_loop(condition)` switches them on or off and returns the new value.
They run in parallel only if Julia was started with more than one thread (e.g.,
`julia -t 4`).

The threaded loops run over the terms of a `CouplingModel`, over the MPOs of a `Vector{MPO}`,
over the sites of a unit cell (VUMPS) and over the candidate Clifford gates (CAMPS). Inside
them, BLAS, Strided and block-sparse threading are switched off (see
[`@threaded_loop`](@ref)).

#### Example:
    # with Julia started as `julia -t 8`
    using_threaded_loop(true)

    H = CouplingModel(os, sites)
    energy, psi = dmrg2(psi0, H, params)
"""
using_threaded_loop() = _using_threaded_loop[]

function using_threaded_loop(condition::Bool)
    _using_threaded_loop[] = condition
    return _using_threaded_loop[]
end

#################################################################################

"""
    macro threaded_loop(code)

Runs the `for` loop `code` with `Threads.@threads` if `using_threaded_loop()` is `true` and
Julia runs with more than one thread, and serially otherwise. Inside a threaded loop, BLAS,
Strided and block-sparse threading are switched off. A result accumulated over the loop
needs a lock, as in the example.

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
