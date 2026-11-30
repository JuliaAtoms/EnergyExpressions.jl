function strcoeff(args...)
    buf = IOBuffer()
    EnergyExpressions.showcoeff(buf, args...)
    String(take!(buf))
end

@testset "Pretty-print coefficients" begin
    @test strcoeff(1, false) == ""
    @test strcoeff(1, true) == "+ "
    @test strcoeff(-1, false) == "- "
    @test strcoeff(-1, true) == "- "

    # Integer coefficients are printed as-is
    @test strcoeff(2, false) == "2"
    @test strcoeff(2, true) == "+ 2"
    @test strcoeff(-2, false) == "- 2"
    @test strcoeff(-2, true) == "- 2"

    # Floating-point coefficients are rounded to six decimals
    @test strcoeff(2.0, false) == "2.0"
    @test strcoeff(2.0, true) == "+ 2.0"
    @test strcoeff(-2.0, false) == "- 2.0"
    @test strcoeff(-2.0, true) == "- 2.0"
    @test strcoeff(1/3, false) == "0.333333"
    @test strcoeff(-1/3, true) == "- 0.333333"
    @test strcoeff(1.0000001, false) == ""

    # Rational coefficients are not rounded either
    @test strcoeff(1//3, false) == "1//3"
    @test strcoeff(-1//3, true) == "- 1//3"

    @test strcoeff(1, false, true) == "1"
    @test strcoeff(1, true, true) == "+ 1"
    @test strcoeff(-1, false, true) == "- 1"
    @test strcoeff(-1, true, true) == "- 1"

    @test strcoeff(im, false) == "im"
    @test strcoeff(im, true) == "+ im"
    @test strcoeff(-im, false) == "- im"
    @test strcoeff(-im, true) == "- im"

    @test strcoeff(2im, false) == "2im"
    @test strcoeff(2im, true) == "+ 2im"
    @test strcoeff(-2im, false) == "- 2im"
    @test strcoeff(-2im, true) == "- 2im"

    @test strcoeff(2.0im, false) == "2.0im"
    @test strcoeff(2.0im, true) == "+ 2.0im"
    @test strcoeff(-2.0im, false) == "- 2.0im"
    @test strcoeff(-2.0im, true) == "- 2.0im"

    @test strcoeff((1+im), false) == "(1 + 1im)"
    @test strcoeff((1+im), true) == "+ (1 + 1im)"
    @test strcoeff(-(1+im), false) == "(-1 - 1im)"
    @test strcoeff(-(1+im), true) == "+ (-1 - 1im)"

    @test strcoeff((1.0+im), false) == "(1.0 + 1.0im)"
    @test strcoeff((1.0+im), true) == "+ (1.0 + 1.0im)"
    @test strcoeff(-(1.0+im), false) == "(-1.0 - 1.0im)"
    @test strcoeff(-(1.0+im), true) == "+ (-1.0 - 1.0im)"
end
