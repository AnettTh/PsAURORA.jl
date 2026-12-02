using AURORA
using CairoMakie
using MAT

file = matopen("/mnt/data/bjorn/Campaigns/Pulsating-aurora/20070324191209r2.mat")
imstack = read(file, "imstack")
for (i, x) in enumerate(imstack)
    println(i, ": ", typeof(x), "  ", x isa AbstractArray ? size(x) : x)
end
t = vec(read(file, "timeV"))

@show t[1:3], t[end]
@show extrema(diff(t))
@show read(file, "event_files")

close(file)

using CairoMakie
Keo = read(file, "Keo")
fig = Figure(size=(900, 300))
ax = Axis(fig[1, 1]; xlabel="frame", ylabel="pixel along slice")
heatmap!(ax, Keo'; colormap=:inferno)
fig

##
file = matopen("/mnt/data/bjorn/Campaigns/Pulsating-aurora/20070324191209r2.mat")
imstack = read(file, "imstack")
close(file)

fig = Figure(size=(1800, 600))
for s in 1:3, k in 1:9
    ax = Axis(fig[s, k]; aspect=DataAspect(), yreversed=true)
    heatmap!(ax, imstack[s][:, :, k]; colormap=:inferno)
    hidedecorations!(ax)
end
fig


##
dir = "/mnt/data/bjorn/Campaigns/Pulsating-aurora/"
for f in ["ElSpec-Pulsating-Aurora-L-20070119-04.mat", "IeMaxTopAtm-01.mat", "Ie_4_ETRP.mat"]
    file = matopen(joinpath(dir, f))
    println("== ", f)
    for name in keys(file)
        v = read(file, name)
        println("  ", rpad(name, 15), typeof(v), "  ", v isa AbstractArray ? size(v) : "")
    end
    close(file)
end


##
dir = "/mnt/data/bjorn/Campaigns/Pulsating-aurora/"

f = matopen(joinpath(dir, "IeMaxTopAtm-01.mat"))
E = vec(read(f, "E")); t = vec(read(f, "t")); Ie = read(f, "IeMaxwellianPulsationOn")
mu_lims = vec(read(f, "mu_lims")); l = read(f, "l_source_B")
close(f)
@show extrema(E), extrema(t), mu_lims, l
@show extrema(Ie), size(Ie)

f = matopen(joinpath(dir, "Ie_4_ETRP.mat"))
Ec = vec(read(f, "Ec")); Ie_curr = vec(read(f, "Ie_curr"))
close(f)
@show extrema(Ec), extrema(Ie_curr)
@show Ec[argmax(Ie_curr)]          # where the spectrum peaks

f = matopen(joinpath(dir, "ElSpec-Pulsating-Aurora-L-20070119-04.mat"))
out = read(f, "ElSpecOut"); close(f)
@show keys(out)
