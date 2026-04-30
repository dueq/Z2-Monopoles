"Monopole Solver" 

using DifferentialEquations, Interpolations, QuadGK, Plots

begin

    x0 = 0.2
    x1 = 13.0
    dx = 0.05


    function Equations!(du, u, p, x)
        K, H, dK, dH = u
        du[1] = dK
        du[2] = dH
        du[3] = K * ((3/4) * H^2 + K^2 - 1) / x^2
        du[4] = (H * 6 * K^2) / x^2                  
    end;

    function Boundaries!(b, u, p, x)
        b[1] = u[begin][1] - (1 - 1e-4)                 # K(0) = 1
        b[2] = u[begin][2] - 1e-6          #2e-5            # H(0) = 0
        b[3] = u[end][1]   - 1e-6   #1e-5                # K(x1) = 0
        b[4] = u[end][2]   - (sqrt(2/3) * x1 - 2.41177)       # H(x1) = sqrt(2/3) * x1 - d

    end;
        
    Guess = [1-x0^2, x0, -x0, 1];              # Guess = [K(0), H(0), K'(0), H'(0)]
        
    Problem = BVProblem(Equations!, Boundaries!, Guess, (x0,x1));

    Solution = @time solve(Problem, MIRK4(), dt = dx/2, reltol = 0.01, abstol= 0.01)

    x, K, H, dK, dH = Solution.t, Solution[1,:], Solution[2,:], Solution[3,:], Solution[4,:];

    function Energy(k,h,dk,dh,x)
        4*dk^2 + (4*(1 - k^2)^2 + (x*dh - h)^2 + 6*(k)^2*(h)^2) / (2*(x)^2) end

    EnergyDensity =  @. Energy(K, H, dK, dH, x);

    EnergyPlot = plot(x, EnergyDensity, xticks = 0:1:x1 , yticks = 0:0.05:0.5, linecolor=:blue, framestyle=:box, label="ℋ(ξ)")
end
    plot(x, K, xticks = 0:1:x1, linecolor=:blue, framestyle=:box, label="K(ξ)")
    FieldsPlot = plot!(x, H./x, xticks = 0:1:x1, linecolor=:blue, linestyle=:dash, framestyle=:box, label="H(ξ)/ξ")
    plot(x,EnergyDensity.*x.^2, linecolor=:blue, framestyle=:box, label=false, xticks=0:1:x1, yticks=0:1:8)
    EnergyDensity[end].*x1.^2
    
    Mass = quadgk(interpolate((x,), EnergyDensity, Gridded(Linear())), minimum(x), maximum(x))[1] + EnergyDensity[begin] * x0 + EnergyDensity[end] * x1
    Error = abs(1 - Mass/2)
    
    Radius = x[argmax(EnergyDensity)]

    plot(x, x .* dH - H, xticks = 0:1:x1 , yticks = 0:0.2:4.2, linecolor=:green, framestyle=:box, label=false)
    w = x1 .* dH[end] - H[end]
    w/sqrt(6)

    epsilon = w^2/2 + 2
    EnergyDensity[end].*x1.^2

    savefig(EnergyPlot, "energy_density_4blue.svg")

    savefig(FieldsPlot, "fields_4blue.svg")
