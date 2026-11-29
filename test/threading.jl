@testset "Threading" begin
    expected_value(i, j) = (i + j) % 3 == 0 ? 0.0 : 1000.0i + j

    @testset "threaded_sparse_builder" begin
        tsb = EnergyExpressions.threaded_sparse_builder

        # Run many times with varying amounts of work per element, such
        # that tasks finish in different orders; this used to give
        # mismatched (I,J,V) triplets when run on multiple threads.
        M, N = 37, 23
        for trial in 1:20
            A = tsb(Float64, M, N; verbosity=0) do i, j, _
                s = 0.0
                for k in 1:rand(1:500)
                    s += sin(k)
                end
                expected_value(i, j) + 0s
            end
            @test A isa SparseMatrixCSC{Float64}
            @test size(A) == (M, N)
            @test A == [expected_value(i, j) for i in 1:M, j in 1:N]
            @test nnz(A) == count(!iszero, expected_value(i, j) for i in 1:M, j in 1:N)
        end

        # Task-local storage is passed to every call
        A = tsb(Int, 4, 5; verbosity=0, task_local=() -> Ref(0)) do i, j, tloc
            tloc[] += 1
            i*j
        end
        @test A == [i*j for i in 1:4, j in 1:5]

        @testset "Empty matrices" begin
            for (M, N) in ((0, 0), (0, 3), (3, 0))
                A = tsb((i, j, _) -> 1.0, Float64, M, N; verbosity=0)
                @test A isa SparseMatrixCSC{Float64}
                @test size(A) == (M, N)
            end
            A = tsb((i, j, _) -> 0.0, Float64, 4, 4; verbosity=0)
            @test size(A) == (4, 4)
            @test nnz(A) == 0
        end
    end

    @testset "threaded_sparse_map" begin
        tsm = EnergyExpressions.threaded_sparse_map

        M, N = 41, 29
        A = sprand(M, N, 0.3)
        for trial in 1:20
            B = tsm(Float64, A; verbosity=0) do v, _
                s = 0.0
                for k in 1:rand(1:500)
                    s += sin(k)
                end
                2v + 0s
            end
            @test B == 2A
        end

        # Elements mapping to zero are dropped
        B = tsm((v, _) -> v > 0.5 ? v : 0.0, Float64, A; verbosity=0)
        @test B == map(v -> v > 0.5 ? v : 0.0, A)
        @test nnz(B) == count(>(0.5), nonzeros(A))

        @test size(tsm((v, _) -> v, Float64, spzeros(0, 0); verbosity=0)) == (0, 0)
        @test nnz(tsm((v, _) -> v, Float64, spzeros(3, 4); verbosity=0)) == 0
    end

    @testset "Matrix construction from configurations" begin
        h = FieldFreeOneBodyHamiltonian()
        g = CoulombInteraction()
        H = h + g

        # Many configurations, to have many rows processed in parallel
        cfgs = [SlaterDeterminant([i, j]) for i in 1:8 for j in i+1:8]
        bcs = BitConfigurations([[i, j] for i in 1:8 for j in i+1:8])
        E1 = Matrix(bcs, H)
        E2 = Matrix(H, cfgs)
        # The old implementation generates the opposite order of all
        # factors (see the "Matrix elements" tests).
        for nv in E2.nzval
            for t in nv.terms
                reverse!(t.factors)
            end
        end
        @test E1 == E2
        for trial in 1:5
            @test Matrix(bcs, H) == E1
            @test Matrix(H, cfgs) == Matrix(H, cfgs)
        end

        @testset "Empty" begin
            E = Matrix(H, SlaterDeterminant{Int}[])
            @test size(E) == (0, 0)
            ebcs = BitConfigurations(Vector{Int}[])
            @test size(Matrix(ebcs, H)) == (0, 0)
        end
    end
end
