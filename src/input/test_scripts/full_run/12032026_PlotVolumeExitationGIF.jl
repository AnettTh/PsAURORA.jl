using CairoMakie
using Printf

runs = [
    (folder="data/12032026_T10keV/window1_dx0.38_a1.5", dx=0.38, α=1.5),
    (folder="data/12032026_T10keV/window2_dx0.8_a1.5",  dx=0.8,  α=1.5),
    (folder="data/12032026_T10keV/window3_dx1.22_a1.5", dx=1.22, α=1.5),
    (folder="data/12032026_T10keV/window4_dx1.64_a1.5", dx=1.64, α=1.5),
    (folder="data/12032026_T10keV/window5_dx2.06_a1.5", dx=2.06, α=1.5)
]

##
field = :Q7774
ves = [load_volume_excitation(run.folder) for run in runs]
A   = stack([getfield(ve, field) for ve in ves]; dims=2)    # [height, position, time]

h   = ves[1].h_atm ./ 1e3                        # km
ts  = ves[1].t
dx  = [run.dx for run in runs]
@show size(A), length(h), length(ts)             # expect (n_h, n_runs, 22)

## Only the heights where there is something to see
h_max = 300.0                                    # km, adjust after looking at the plot
ih = findall(h .≤ h_max)

vals = filter(x -> isfinite(x) && x > 0, vec(A[ih, :, :]))
colorrange = (maximum(vals) / 1e3, maximum(vals))

frame  = Observable(A[ih, :, 1]')                # [position, height]
t_text = Observable("")

fig = Figure(size=(700, 450))
ax = Axis(fig[1, 1]; xlabel="dx [km]", ylabel="height [km]", title="Volume excitation rate ($field)")
hm = heatmap!(ax, dx, h[ih], frame; colormap=:inferno, colorrange=colorrange,
              lowclip=:black, colorscale=log10)
Colorbar(fig[1, 2], hm; label="Excitation rate")
text!(ax, 0.02, 0.96; text=t_text, space=:relative, align=(:left, :top), color=:white)

mkpath("src/input/test_scripts/full_run/figures")
record(fig, "src/input/test_scripts/full_run/figures/12032026_10keV/VolumeExcitationGIFS/$(field).gif",
       eachindex(ts); framerate=5) do k
    frame[]  = A[ih, :, k]'
    t_text[] = @sprintf("t = %.2f s", ts[k])
end
