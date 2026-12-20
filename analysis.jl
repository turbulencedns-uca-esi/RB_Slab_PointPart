using DelimitedFiles
using Statistics
using HDF5

# ------------------------------------------------------------------
# Nusselt numbers: compare the means of the last two windows of the
# record (window = min(1000, half the record)) as a convergence check.
#   nu_vol.out   : time, Nu_vol (<wT>), <T>
#   nu_plate.out : time, Nu_bottom, Nu_top
#   nu_diss.out  : time, Nu_eps_u, Nu_eps_T
# Results go to nu_avg.out (the input files are left untouched).
# ------------------------------------------------------------------
function lastwindows(file, col)
    d = readdlm(file)
    n = size(d, 1)
    n < 2 && error("$file has fewer than 2 rows")
    w = min(1000, n ÷ 2)
    av1 = mean(d[n-2w+1:n-w, col])
    av2 = mean(d[n-w+1:n, col])
    return av1, av2
end

results = []
for (file, col, label) in [("nu_vol.out", 2, "Nu_vol"),
                           ("nu_plate.out", 2, "Nu_bottom"),
                           ("nu_plate.out", 3, "Nu_top"),
                           ("nu_diss.out", 2, "Nu_eps_u"),
                           ("nu_diss.out", 3, "Nu_eps_T")]
    isfile(file) || continue
    av1, av2 = lastwindows(file, col)
    diff = abs((av2 - av1) / av2) * 100
    diff > 2 && println("$label: difference between last two windows greater than 2% ($(round(diff, digits=2))%)")
    push!(results, [label av1 av2])
end
writedlm("nu_avg.out", vcat(results...))

# volume rms velocities: time, vx_rms, vy_rms, vz_rms, ...
rms = readdlm("rms_vel.out")
n = size(rms, 1)
i0 = max(1, n - 2500 + 1)
col2 = mean(rms[i0:end, 2])
col3 = mean(rms[i0:end, 3])
writedlm("avg_rms_vals", [col2 col3])

# ------------------------------------------------------------------
# Mean and rms profiles from the statistics files.
# The *_mean / *_rms datasets are (n2m, n3m) sums over the samples of
# the x-averaged q and q^2; averaging_time is the number of samples.
# rms(z) = sqrt(<q^2> - <q>^2) with <> over time, x and y.
# vz lives at zc(k), everything else at zm(k).
# ------------------------------------------------------------------
A, Ad = h5open("stafield_master.h5", "r") do f
            read(f)
        end, h5open("stafield_data.h5", "r") do fd
            read(fd)
        end
nt = A["averaging_time"]

prof(name) = vec(mean(Ad[name] ./ nt, dims=1))
rmsprof(q) = sqrt.(max.(prof(q * "_rms") .- prof(q * "_mean") .^ 2, 0.0))

vxmean, vymean, vzmean = prof("Vx_mean"), prof("Vy_mean"), prof("Vz_mean")
tempmean = prof("temp_mean")
vxrms, vyrms, vzrms = rmsprof("Vx"), rmsprof("Vy"), rmsprof("Vz")
temprms = rmsprof("temp")

zm = A["Z_cordin"]                     # cell centres zm(1:n3m)
grid = readdlm("axicor.out")           # k, zc, zm, g3rc, g3rm
zc = grid[1:length(zm), 2]             # faces zc(1:n3m), where vz lives

using Plots
plotly()
plot(zc, vzrms, label="vz rms")
plot!(zm, vyrms, label="vy rms")
plot!(zm, vxrms, label="vx rms")
