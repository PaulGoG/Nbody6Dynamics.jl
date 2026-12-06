# Included by runtests.jl inside its top-level test set; the helpers and
# constants of that file are in scope.
#
# Paired comparison of sweep arms (roadmap 4.4): Student-t quantiles and tail
# probabilities against tabulated values, Holm's correction, the paired shift with
# its equivalence and difference tests on synthetic arms (an injected shift found,
# a null arm equivalent, the family-wise error of many null arms bounded), and the
# window mean of a difference of two series.

using StableRNGs: StableRNG

@testset "Paired comparison of arms" begin
    nd = Nbody6Dynamics

    @testset "Student t" begin
        # Tabulated two-sided 95 % and one-sided 95 % quantiles
        @test isapprox(nd._student_t_quantile(0.975, 10), 2.228138852; atol = 1e-8)
        @test isapprox(nd._student_t_quantile(0.95, 4), 2.131846786; atol = 1e-8)
        @test isapprox(nd._student_t_quantile(0.975, 1), 12.70620474; atol = 1e-6)
        @test isapprox(nd._student_t_quantile(0.025, 10), -2.228138852; atol = 1e-8)
        @test nd._student_t_quantile(0.5, 7) == 0.0
        for ν in (1, 3, 9, 30), p in (0.01, 0.2, 0.7, 0.99)
            @test isapprox(nd._student_t_cdf(nd._student_t_quantile(p, ν), ν), p; atol = 1e-10)
        end
        @test nd._student_t_cdf(0.0, 5) == 0.5
        @test isapprox(nd._student_t_cdf(-1.3, 6) + nd._student_t_cdf(1.3, 6), 1.0; atol = 1e-14)
        @test_throws ArgumentError nd._student_t_quantile(1.0, 3)
    end

    @testset "Holm's correction" begin
        @test nd.holm_adjust([0.01, 0.04, 0.03]) ≈ [0.03, 0.06, 0.06]
        @test nd.holm_adjust([0.5, NaN, 0.01]) ≈ [0.5, NaN, 0.02] nans = true
        @test nd.holm_adjust([0.9, 0.8]) == [1.0, 1.0]
    end

    @testset "paired shift on synthetic arms" begin
        rng = StableRNG(4401)
        n = 8
        σ_floor = 0.01                                   # chaos floor of the window means
        null = 0.01 .* randn(rng, n)
        shifted = 0.05 .+ 0.01 .* randn(rng, n)          # five floors
        r0 = nd.paired_shift(null; margin = 3σ_floor)
        r1 = nd.paired_shift(shifted; margin = 3σ_floor)
        @test r0.n == n && r0.p_equivalence < 0.05 && r0.p_difference > 0.05
        @test r1.p_difference < 0.05 && r1.p_equivalence > 0.05
        @test r1.ci_low > 0 && r0.ci_low < 0 < r0.ci_high
        @test isnan(nd.paired_shift([1.0]; margin = 1.0).mean)
        @test nd.paired_shift([0.0, 0.0, 0.0]; margin = 0.1).p_equivalence == 0.0
        # Family-wise error under Holm: 200 null arms with a zero margin
        p = [nd.paired_shift(0.01 .* randn(rng, n); margin = 0.0).p_difference for _ in 1:200]
        @test count(<(0.05), p) > 0                      # uncorrected tests reject some
        @test count(<(0.05), nd.holm_adjust(p)) ≤ 1      # the corrected family hardly ever
    end

    @testset "paired shift against closed forms and Student's data" begin
        # Student's distribution function is closed for one and two degrees of freedom,
        # F₁(t) = 1/2 + atan(t)/π and F₂(t) = 1/2 + t/(2√(2 + t²)), and so is the quantile
        # of the latter, (2p − 1)/√(2p(1 − p))
        r = nd.paired_shift([0.1, 0.2, 0.3]; margin = 0.5)      # mean 0.2, se 0.1/√3, ν = 2
        @test r.mean ≈ 0.2 && r.se ≈ 0.1 / sqrt(3)
        @test isapprox(r.p_equivalence, 1 / 2 - 3 * sqrt(3) / (2 * sqrt(29)); atol = 1e-12)  # F₂(−3√3)
        @test isapprox(r.p_difference, 1 - sqrt(6 / 7); atol = 1e-12)             # 2(1 − F₂(2√3))
        half = 0.9 / sqrt(0.095) * 0.1 / sqrt(3)                                  # α = 0.05
        @test isapprox(r.ci_low, 0.2 - half; atol = 1e-9)
        @test isapprox(r.ci_high, 0.2 + half; atol = 1e-9)
        # the other one-sided test decides for a shift towards −margin
        r = nd.paired_shift([-0.1, -0.2, -0.3]; margin = 0.5)
        @test isapprox(r.p_equivalence, 1 / 2 - 3 * sqrt(3) / (2 * sqrt(29)); atol = 1e-12)
        r = nd.paired_shift([0.0, 0.2]; margin = 1.0)           # mean 0.1, se 0.1, ν = 1
        @test isapprox(r.p_equivalence, 1 / 2 - atan(9) / π; atol = 1e-12)        # F₁(−9)
        @test isapprox(r.p_difference, 0.5; atol = 1e-12)                         # 2(1 − F₁(1))
        # Student (1908, doi:10.1093/biomet/6.1.1), the paired sleep data: t = 4.0621 with
        # nine degrees of freedom, two-sided p = 0.002833, 95 % interval of the mean
        # difference from 0.7001142 to 2.4598858 h (the values R's `t.test` prints for them)
        sleep = [1.2, 2.4, 1.3, 1.3, 0.0, 1.0, 1.8, 0.8, 4.6, 1.4]
        r = nd.paired_shift(sleep; margin = 1.0, α = 0.025)
        @test isapprox(r.mean / r.se, 4.0621; atol = 5e-5)
        @test isapprox(r.p_difference, 0.002833; atol = 5e-7)
        @test isapprox(r.ci_low, 0.7001142; atol = 5e-8)
        @test isapprox(r.ci_high, 2.4598858; atol = 5e-8)
        # no scatter: decided without a test, equivalence first in the verdict
        r = nd.paired_shift([0.02, 0.02, 0.02]; margin = 0.1)
        @test r.se == 0 && r.p_equivalence == 0.0 && r.p_difference == 0.0
        @test r.ci_low == r.ci_high == 0.02
        @test nd.paired_shift([0.2, 0.2]; margin = 0.1).p_equivalence == 1.0
        @test nd.paired_shift([0.0, 0.0]; margin = 0.0).p_equivalence == 1.0
        @test nd.paired_shift([0.0, 0.0]; margin = 0.0).p_difference == 1.0
        # equal samples whose rounded mean is not the value (sum(fill(0.87, 10)) / 10 is
        # 0.8699999999999999): no scatter all the same, and at the margin not equivalent
        for (c, n) in ((0.87, 10), (0.37, 3), (0.1, 7), (-0.87, 10))
            r = nd.paired_shift(fill(c, n); margin = abs(c))
            @test r.se == 0 && r.mean == c && r.ci_low == r.ci_high == c
            @test r.p_equivalence == 1.0 && r.p_difference == 0.0
            @test nd.paired_shift(fill(c, n); margin = 2 * abs(c)).p_equivalence == 0.0
        end
        # zeros of either sign are equal samples with the mean +0.0, in any order
        for zeros_of in ([-0.0, 0.0], [0.0, -0.0], [-0.0, -0.0])
            r = nd.paired_shift(zeros_of; margin = 0.1)
            @test r.mean === 0.0 && r.ci_low === 0.0 && r.se == 0 && r.p_difference == 1.0
        end
        # scatter at the level of rounding is scatter: the test decides
        r = nd.paired_shift([0.87, nextfloat(0.87)]; margin = 0.5)
        @test r.se > 0 && r.p_equivalence > 0.5
    end

    @testset "window mean of a difference" begin
        t = collect(0.0:1.0:10.0)
        a = (t, 2.0 .* t)
        b = (t .+ 0.5, 2.0 .* (t .+ 0.5) .- 1.0)       # the same line shifted down by 1
        @test isapprox(nd._window_mean_difference(a, b, 0.0), 1.0; atol = 1e-12)
        @test isapprox(nd._window_mean_difference(a, b, 4.0), 1.0; atol = 1e-12)
        @test isnan(nd._window_mean_difference(a, b, 20.0))
        @test isapprox(nd._window_mean(a, 5.0), 15.0; atol = 1e-12)
        # Times must be strictly increasing (the interpolation assumes it)
        unsorted = ([0.0, 2.0, 1.0, 3.0], [1.0, 1.0, 1.0, 1.0])
        repeated = ([0.0, 1.0, 1.0, 3.0], [1.0, 1.0, 1.0, 1.0])
        @test_throws ArgumentError nd._window_mean_difference(unsorted, b, 0.0)
        @test_throws ArgumentError nd._window_mean_difference(a, repeated, 0.0)
        @test_throws ArgumentError nd._window_mean(unsorted, 0.0)
    end
end
