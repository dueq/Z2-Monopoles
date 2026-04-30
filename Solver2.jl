"Monopole Solver" 

using DifferentialEquations, Interpolations, QuadGK, Plots

begin

    x0 = 0.1
    x1 = 15.0
    dx = 0.02

function  k(x)  x/sinh(x)                            end
function dk(x)  1/sinh(x) - x/(sinh(x)^2) * cosh(x)  end
function  h(x)  x/tanh(x) - 1                        end
function dh(x)  1/tanh(x) - x/(sinh(x)^2)            end

function  kv(x)   k(sqrt(1/2)*x)                     end
function dkv(x)  dk(sqrt(1/2)*x) * sqrt(1/2)         end
function  hv(x)   h(sqrt(1/2)*x)                     end
function dhv(x)  dh(sqrt(1/2)*x) * sqrt(1/2)         end

function Equations!(du, u, p, x)
    K, H1, H2, dK, dH1, dH2 = u
    du[1] = dK 
    du[2] = dH1
    du[3] = dH2
    du[4] = K * ((1/2) * H1^2 + (1/2) * H2^2 + K^2 - 1) / x^2
    du[5] = (2 * K^2 * H1) / x^2
    du[6] = (2 * K^2 * H2) / x^2                 
end

function Boundaries!(b, u, p, x)
    b[1] = u[begin][1] - kv(x0)
    b[2] = u[begin][2] - hv(x0)
    b[3] = u[begin][3] - hv(x0) 
    b[4] = u[end][1]   - kv(x1)
    b[5] = u[end][2]   - hv(x1)
    b[6] = u[end][3]   - hv(x1)
 end

Guess = [kv(x0),hv(x0),hv(x0),dkv(x0),dhv(x0),dhv(x0)]            

Problem = BVProblem(Equations!, Boundaries!, Guess, (x0,x1));

Solution = @time solve(Problem, MIRK6(), dt = dx/2, reltol = 0.001, abstol = 0.001);

x, K, H1, H2, dK, dH1, dH2 = Solution.t, Solution[1,:], Solution[2,:], Solution[3,:], Solution[4,:], Solution[5,:], Solution[6,:];

function Energy(k,h1,h2,dk,dh1,dh2,x) 
    2*dk^2 + (2*(1 - k^2)^2 + (x*dh1 - h1)^2 + (x*dh2 - h2)^2 + 2*(k)^2*(h1)^2 + 2*(k)^2*(h2)^2)/(2*(x)^2)
end

EnergyDensity =  @. Energy(K, H1, H2, dK, dH1, dH2, x);

EnergyDensity2 = plot(x, EnergyDensity, xticks = 0:1:x1 , yticks = 0:0.02:0.5, linecolor=:black, framestyle=:box, label="ℋ(ξ)")
end

plot(x, K, xticks = 0:1:x1, linecolor=:black, framestyle=:box, label="K(ξ)") # K(x)                       # K(x)

Fields2 = plot!(x, H1./x, xticks = 0:1:x1, linecolor=:black, linestyle=:dash, framestyle=:box, label="H₁(ξ)/ξ, H₂(ξ)/ξ") # H(x)
plot!(x, H2./x, xticks = 0:1:x1, linecolor=:black, framestyle=:box, label="H₂(ξ)/ξ")   

EnergySurface2 = plot(x,EnergyDensity.*x.^2, linecolor=:black, framestyle=:box, label=false, xticks=0:1:x1, yticks=0:0.2:8) # E(x)x^" 
EnergyDensity[end].*x1.^2

x1

Mass = quadgk(interpolate((x,), EnergyDensity, Gridded(Linear())), minimum(x), maximum(x))[1] + EnergyDensity[begin] * x0/2 + EnergyDensity[end] * x1

Error = abs(1 - Mass/sqrt(2))

Radius = x[argmax(EnergyDensity)]

Tail2 = plot(x, x .* dH1 - H1, xticks = 0:1:x1 , yticks = 0:0.2:4.2, linecolor=:black, framestyle=:box, label="H'(ξ)ξ - H(ξ)")
Dropoff = x1 .* dH1[end] - H1[end]

savefig(EnergyDensity2, "EnergyDensity2.svg")
savefig(EnergySurface2, "EnergySurface2.svg")
savefig(Fields2, "Fields2.svg")
savefig(Tail2, "Tail2.svg")
