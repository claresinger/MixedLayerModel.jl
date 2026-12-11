using MixedLayerModel
using Plots
using NCDatasets
include("mlm_solve_funcs.jl")

exp_path = "experiments/figures/20260812_critical_co2_ECS_bT/";
mkpath(exp_path)

function co2_loop(par; co2try=400:200:3000)
    dt, tmax = 10.0, 100.0; # days

    # 400 ppm
    par.stype = fixSST();
    par.CO2 = 400;
    u0, sol = run_mlm(par, dt=3600.0*24.0*dt, tspan=(0.0,3600.0*24.0*tmax), quiet=true);
    uf = sol.u[end];
    zb = calc_LCL(uf);
    LWP = incloud_LWP(uf, zb);
    OHU_400 = calc_OHU(uf,par,LWP,par.stype);

    # upsteps
    par.stype = varSST();
    for co2i in co2try
        par.CO2 = co2i;
        par.OHU = OHU_400;
        
        u0, sol = run_mlm_from_init(uf, par, dt=3600.0*24.0*dt, tspan=(0.0,3600.0*24.0*tmax), quiet=true);
        uf = sol.u[end];
        if uf[5] < 0.3
            return co2i
        end
    end
    return NaN
end

par = upCO2();
par.etype = enBal();
par.fttype = co2EIS();
par.rtype = varRad();

# adjust tunable parameters
par.Cd = 7.9e-4;
par.α_vent = 1.69e-3;
par.SW_b = 140;
par.ECS = 1.5;

N = 7
x_list = zeros(1,N)
co2c_list = zeros(1,N)

# create output netcdf file
isfile(exp_path*"critical_co2.nc") ? rm(exp_path*"critical_co2.nc") : "no file"
ds = Dataset(exp_path*"critical_co2.nc","c")
defDim(ds,"var",1)
defDim(ds,"x",N)
defVar(ds,"var",["ECS"],("var",))

# ECS
x_list[1,:] = range(2/3,4/3,N) .* 1.5
for (i,x) in enumerate(x_list[1,:])
    print(i,"\t",x,"\t")
    par.ECS = x
    co2c_list[1,i] = co2_loop(par, co2try=500:50:2000)
    println(co2c_list[1,i])
end
par.ECS = 1.5

defVar(ds,"Xval",x_list,("var","x"))
defVar(ds,"critCO2",co2c_list,("var","x"))
print(ds)
close(ds)


##
# plot
##

exp_path = "experiments/figures/20260812_critical_co2_ECS_bT/";
ds = Dataset(exp_path*"critical_co2.nc","r")
# println(ds)
x_list = ds["Xval"]
co2c_list = ds["critCO2"]
println(co2c_list[:])
N = length(co2c_list[1,:])
# println(N)

# plot
default = Int(ceil(N/2))
ms = 6
pECS = plot(x_list[1,:], co2c_list[1,:], 
    marker=:circle, markersize=ms, color=:black, markerstrokewidth=0, label=false, 
    xlabel="ECS = b_T [K]", ylabel="Critical CO₂ [ppmv]", ylims=[500,2000],
    title="a)", titleloc=:left, titlefont = font(10))
plot!([x_list[1,default]], [co2c_list[1,default]], 
    marker=:circle, markersize=ms, color=:red3, markerstrokewidth=0, label=false)

plot(pECS, layout=(1,1), size=(300,300), dpi=300, 
    left_margin=5Plots.mm, bottom_margin=5Plots.mm)
# savefig(exp_path*"co2_crit_params.png")
savefig(exp_path*"co2_crit_params.pdf")

close(ds)