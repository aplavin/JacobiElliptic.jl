@testset "Metal" begin
    metal_loaded = false

    @static if Sys.isapple()
        try
            @eval using Metal
            metal_loaded = true
        catch _
            metal_loaded = false
        end
    end

    if !Sys.isapple()
        @info "Skipping Metal tests on non-Apple platforms."
        @test true
    elseif !metal_loaded
        @info "Skipping Metal tests because Metal.jl is not available in the test environment."
        @test true
    elseif isempty(Metal.devices())
        @info "Skipping Metal tests because no Metal device is available."
        @test true
    else
        ms = Float32[0.01, 0.1, 0.5, 0.9]
        us = Float32[0.1, 0.4, 0.8, 1.2]
        m_gpu = Metal.MtlArray(ms)
        u_gpu = Metal.MtlArray(us)

        @testset "Default API" begin
            k_gpu = K.(m_gpu)
            @test k_gpu isa Metal.MtlArray
            e_gpu = E.(m_gpu)
            @test e_gpu isa Metal.MtlArray
            f_gpu = F.(u_gpu, 0.5f0)
            @test f_gpu isa Metal.MtlArray
            pi_gpu = Pi.(0.2f0, u_gpu, 0.5f0)
            @test pi_gpu isa Metal.MtlArray

            @test Array(k_gpu) ≈ K.(ms)
            @test Array(e_gpu) ≈ E.(ms)
            @test Array(f_gpu) ≈ F.(us, 0.5f0)
            @test Array(pi_gpu) ≈ Pi.(0.2f0, us, 0.5f0)

            φ_near_half_pi = 1.5703955f0
            m_near_one = 0.9919552f0
            f_near_gpu = F.(Metal.MtlArray(Float32[φ_near_half_pi]), m_near_one)
            f_near_reference = F(Float64(φ_near_half_pi), Float64(m_near_one))
            @test only(Array(f_near_gpu)) ≈ f_near_reference rtol=5e-6
            f_unit_gpu = F.(Metal.MtlArray(Float32[φ_near_half_pi]), 1f0)
            @test only(Array(f_unit_gpu)) ≈ F(Float64(φ_near_half_pi), 1.0) rtol=5e-6
            f_endpoint_gpu = F.(Metal.MtlArray([Float32(π / 2)]), 1f0)
            @test only(Array(f_endpoint_gpu)) == Inf32

            # n > 1 uses a parameter transformation; its inner evaluation must
            # remain nonrecursive so it can run in a Metal kernel.
            n_gt_one = 1.0000001f0
            φ_gt_one = 1.6302493f0
            m_gt_one = 0.9919553f0
            pi_gt_one_gpu = Pi.(Metal.MtlArray(Float32[n_gt_one]), φ_gt_one, m_gt_one)
            @test only(Array(pi_gt_one_gpu)) ≈ Pi(n_gt_one, φ_gt_one, m_gt_one) rtol=1e-4
        end

        @testset "Jacobi API" begin
            sn_gpu = sn.(u_gpu, 0.5f0)
            @test sn_gpu isa Metal.MtlArray
            cn_gpu = cn.(u_gpu, 0.5f0)
            @test cn_gpu isa Metal.MtlArray
            dn_gpu = dn.(u_gpu, 0.5f0)
            @test dn_gpu isa Metal.MtlArray
            sc_gpu = sc.(u_gpu, 0.5f0)
            @test sc_gpu isa Metal.MtlArray
            sd_gpu = sd.(u_gpu, 0.5f0)
            @test sd_gpu isa Metal.MtlArray

            @test Array(sn_gpu) ≈ sn.(us, 0.5f0)
            @test Array(cn_gpu) ≈ cn.(us, 0.5f0)
            @test Array(dn_gpu) ≈ dn.(us, 0.5f0)
            @test Array(sc_gpu) ≈ sc.(us, 0.5f0)
            @test Array(sd_gpu) ≈ sd.(us, 0.5f0)
        end

        @testset "Algorithm Dispatch" begin
            fukushima_k_gpu = K.(Ref(Fukushima()), m_gpu)
            @test fukushima_k_gpu isa Metal.MtlArray
            carlson_f_gpu = F.(Ref(Carlson()), u_gpu, 0.5f0)
            @test carlson_f_gpu isa Metal.MtlArray
            fukushima_sn_gpu = sn.(Ref(Fukushima()), u_gpu, 0.5f0)
            @test fukushima_sn_gpu isa Metal.MtlArray

            @test Array(fukushima_k_gpu) ≈ K.(Ref(Fukushima()), ms)
            @test Array(carlson_f_gpu) ≈ F.(Ref(Carlson()), us, 0.5f0)
            @test Array(fukushima_sn_gpu) ≈ sn.(Ref(Fukushima()), us, 0.5f0)
        end

        @testset "complete_integrals, incomplete_integrals" begin
            (; complete_integrals, incomplete_integrals) = JacobiElliptic.CarlsonAlg
            fepi(φ, m) = let r = incomplete_integrals(φ, m, (m / 2,)), c = complete_integrals(m, (m / 2,))
                (r.F, r.E, only(r.Pi), c.K, c.E, only(c.Pi))
            end
            φs = Float32[-1.0, 0.3, 2.0, 7.0]
            ms = Float32[0.0, 0.4, 0.7, 0.95]
            r_gpu = fepi.(Metal.MtlArray(φs), Metal.MtlArray(ms))
            @test r_gpu isa Metal.MtlArray
            @test all(map((a, b) -> all(map(≈, a, b)), Array(r_gpu), fepi.(φs, ms)))
        end

        @testset "DRFDJ" begin
            rfdj3(x, y, p) = JacobiElliptic.CarlsonAlg.DRFDJ(x, y, 1f0, (p, p / 2, 2p))
            xs = Float32[0.0, 0.2, 0.7, 1.0]
            ys = Float32[0.3, 0.9, 0.5, 1.0]
            ps = Float32[0.1, 0.6, 0.9, 1.0]
            r_gpu = rfdj3.(Metal.MtlArray(xs), Metal.MtlArray(ys), Metal.MtlArray(ps))
            @test r_gpu isa Metal.MtlArray
            @test all(map((a, b) -> all(map(≈, Iterators.flatten(a), Iterators.flatten(b))), Array(r_gpu), rfdj3.(xs, ys, ps)))
        end
    end
end
