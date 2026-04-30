"Monopole Solver Index 10" 

using DifferentialEquations, Interpolations, QuadGK, Plots

begin

    x0 = 0.1
    x1 = 16.8
    dx = 0.06

    function Equations!(du, u, p, x)
        K, H1, H2, dK, dH1, dH2 = u
        du[1] = dK
        du[2] = dH1
        du[3] = dH2
        du[4] = K * ((3/5) * H1^2 + (1/10) * H2^2 + K^2 - 1) / x^2
        du[5] = (12 * K^2 * H1) / x^2
        du[6] = (2 * K^2 * H2) / x^2                 end

    function Boundaries!(b, u, p, x)
        b[1] = u[begin][1] - (1 - 1e-3)
        b[2] = u[begin][2] - 1e-4
        b[3] = u[begin][3] - 1e-3 
        b[4] = u[end][1] - 1e-5
        b[5] = u[end][2] - (sqrt(4/5) * x1 - 4.123344)
        b[6] = u[end][3] - (sqrt(1/5) * x1 - 1.710312)
    end;
        
    Guess = [1-x0^2, x0, x0, -x0, -x0, 1];              # Guess = [K(0), H1(0), H2(0), K'(0), H1'(0), H2'(0)]
        
    Problem = BVProblem(Equations!, Boundaries!, Guess, (x0,x1));

    Solution = @time solve(Problem, MIRK4(), dt = dx/2, reltol = 0.001, abstol= 0.001)

    x, K, H1, H2, dK, dH1, dH2 = Solution.t, Solution[1,:], Solution[2,:], Solution[3,:], Solution[4,:], Solution[5,:], Solution[6,:];

    function Energy(k,h1,h2,dk,dh1,dh2,x)
        10*dk^2 + (10*(1 - k^2)^2 + (x*dh1 - h1)^2 + (x*dh2 - h2)^2 + 12*(k)^2*(h1)^2 + 2*(k)^2*(h2)^2)/(2*(x)^2)
    end

    EnergyDensity =  @. Energy(K, H1, H2, dK, dH1, dH2, x);

    EnergyDensity10 = plot(x, EnergyDensity, xticks = 0:1:x1, yticks = 0:0.05:1, linecolor=:blue, framestyle=:box, label="ℋ(ξ)")
end
    plot(x, K, xticks = 0:1:x1, yticks = 0:0.1:x1, linecolor=:blue, framestyle=:box, label="K(ξ)")
    plot!(x, H1./x, xticks = 0:1:x1, linecolor=:blue, linestyle=:dash, framestyle=:box, label="H₁(ξ)/ξ")
    
    Fields10 = plot!(x, H2./x, xticks = 0:1:x1, linecolor=:blue, linestyle=:dashdotdot, framestyle=:box, label="H₂(ξ)/ξ")

    EnergySurface10 = plot(x,EnergyDensity.*x.^2, linecolor=:blue, framestyle=:box, label="ℋ(ξ)ξ²", xticks=0:1:x1, yticks=0:1:argmax(EnergyDensity))
    EnergyDensity[end]*x1^2

    Mass = quadgk(interpolate((x,), EnergyDensity, Gridded(Linear())), minimum(x), maximum(x))[1] + EnergyDensity[begin] * x0/2 + EnergyDensity[end] * x1
    Radius = x[argmax(EnergyDensity)]

    plot(x, x .* dH1 - H1, xticks = 0:1:x1 , yticks = 0:0.2:4.2, linecolor=:blue, framestyle=:box, label="H₁'(ξ)ξ - H₁(ξ)")
    w1 = x1 .* dH1[end] - H1[end]

    plot!(x, x .* dH2 - H2, xticks = 0:1:x1 , yticks = 0:0.2:4.2, linecolor=:blue, linestyle=:dash, framestyle=:box, label="H₂'(ξ)ξ - H₂(ξ)")
    w2 = x1 .* dH2[end] - H2[end]

    10/2 + (w1^2+w2^2)/2

    savefig(EnergyDensity10, "EnergyDensity10.svg")
    savefig(EnergySurface10, "EnergySurface10.svg")
    savefig(Fields10, "Fields10.svg")
