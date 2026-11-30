# https://julialang.org/blog/2023/07/PSA-dont-use-threadid/
using Base.Threads: nthreads, @spawn
function tmapreduce(f, op, itr; tasks_per_thread::Int = 2, kwargs...)
    chunk_size = max(1, length(itr) ÷ (tasks_per_thread * nthreads()))
    tasks = map(Iterators.partition(itr, chunk_size)) do chunk
        @spawn mapreduce(f, op, chunk; kwargs...)
    end
    mapreduce(fetch, op, tasks; kwargs...)
end

# Each task collects the row indices, column indices, and values of
# the non-zero elements of its chunk, and returns them as a tuple. By
# fetching these tuples (instead of e.g. pushing them to three separate
# Channels, whose `put!`s from different tasks may interleave), we are
# guaranteed that the (I,J,V) triplets stay together.
function _assemble_sparse(tasks, ::Type{T}, M, N) where T
    IJVs = fetch.(tasks)
    sparse(reduce(vcat, (IJV[1] for IJV in IJVs), init=Int[]),
           reduce(vcat, (IJV[2] for IJV in IJVs), init=Int[]),
           reduce(vcat, (IJV[3] for IJV in IJVs), init=T[]), M, N)
end

function threaded_sparse_builder(fun::Function, ::Type{T}, M, N;
                                 tasks_per_thread::Int = 2,
                                 task_local::Function=()->(),
                                 verbosity=1) where T
    ci = CartesianIndices((M,N))
    nt = Threads.nthreads()
    chunk_size = max(1, length(ci) ÷ (tasks_per_thread * nt))
    chunks = Iterators.partition(ci, chunk_size)
    nc = length(chunks)

    verbosity > 1 && @info "Threaded $(M)×$(N) SparseMatrixCSC{$T} builder; $(nt) threads, $(tasks_per_thread) tasks/thread ⟹ $(nc) chunks of size $(chunk_size)"

    p = verbosity > 0 ? Progress(M*N) : nothing

    tasks = map(chunks) do chunk
        Threads.@spawn begin
            I = Int[]
            J = Int[]
            V = T[]
            tloc = task_local()

            for ii in chunk
                i,j = ii[1],ii[2]
                v = fun(i,j,tloc)

                isnothing(p) || ProgressMeter.next!(p)
                iszero(v) && continue

                push!(I, i)
                push!(J, j)
                push!(V, v)
            end
            (I, J, V)
        end
    end
    A = _assemble_sparse(tasks, T, M, N)
    isnothing(p) || ProgressMeter.finish!(p)
    A
end

function threaded_sparse_map(fun::Function, ::Type{T}, A::SparseMatrixCSC;
                             tasks_per_thread::Int = 2,
                             task_local::Function=()->(),
                             verbosity=1) where T
    M,N = size(A)
    _nnz = nnz(A)
    nt = Threads.nthreads()
    # We only parallelize over columns for now, since findnz copies
    # data, whereas nzrange just returns a range of which structural
    # non-zeros belong to a given column.
    chunk_size = max(1, N ÷ (tasks_per_thread * nt))
    chunks = Iterators.partition(1:N, chunk_size)
    nc = length(chunks)

    verbosity > 1 && @info "Threaded $(M)×$(N) SparseMatrixCSC{$T} builder, max $(_nnz) structural non-zeros; $(nt) threads, $(tasks_per_thread) tasks/thread ⟹ $(nc) chunks of size $(chunk_size)"

    p = verbosity > 0 ? Progress(_nnz) : nothing

    rows = rowvals(A)
    vals = nonzeros(A)

    tasks = map(chunks) do chunk
        Threads.@spawn begin
            I = Int[]
            J = Int[]
            V = T[]
            tloc = task_local()

            for j in chunk
                for ind in nzrange(A, j)
                    i = rows[ind]
                    v = fun(vals[ind], tloc)

                    isnothing(p) || ProgressMeter.next!(p)
                    iszero(v) && continue

                    push!(I, i)
                    push!(J, j)
                    push!(V, v)
                end
            end
            (I, J, V)
        end
    end
    B = _assemble_sparse(tasks, T, M, N)
    isnothing(p) || ProgressMeter.finish!(p)
    B
end
