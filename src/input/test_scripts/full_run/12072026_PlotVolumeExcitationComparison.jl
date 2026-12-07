using AURORA
using CairoMakie
using Printf

## Datasets: one base folder per characteristic temperature
base_folders = [
    (base="data/12032026_T10keV", T_label="T∥ = 10 keV"),
    (base="data/12022026_T20keV", T_label="T∥ = 20 keV"),
    (base="data/12042026_T30keV", T_label="T∥ = 30 keV"),
]

# Windows (same in every dataset)
windows = [
    (name="window1_dx0.38_a1.5", dx=0.38),
    (name="window2_dx0.8_a1.5",  dx=0.8),
    (name="window3_dx1.22_a1.5", dx=1.22),
    (name="window4_dx1.64_a1.5", dx=1.64),
    (name="window5_dx2.06_a1.5", dx=2.06),
]
dx = [w.dx for w in windows]

field = :Q6730

## Load every dataset into A_all[i_dataset] = [height, position, time]
A_all = []
h  = nothing
ts = nothing
for dataset in base_folders
    ves = []
    for w in windows
        folder = joinpath(dataset.base, w.name)
        push!(ves, load_volume_excitation(folder))
    end

    A = stack([getfield(ve, field) for ve in ves]; dims=2)
    push!(A_all, A)

    # Height and time grids from the first dataset; check the others match
    if h === nothing
        h  = ves[1].h_atm ./ 1e3        # km
        ts = ves[1].t
    else
        @assert length(ves[1].t) == length(ts) "Time grids differ between datasets"
        @assert ves[1].h_atm ./ 1e3 ≈ h "Height grids differ between datasets"
    end
end
n_sets = length(A_all)

## Only the heights where there is something to see
h_max = 200.0                           # km
ih = findall(h .≤ h_max)

## Shared colour range over all datasets, all positions, all times
vals = Float64[]
for A in A_all
    for x in A[ih, :, :]
        if isfinite(x) && x > 0
            push!(vals, x)
        end
    end
end
colorrange = (maximum(vals) / 1e3, maximum(vals))

## Figure: one panel per dataset, side by side
fig = Figure(size=(1300, 450))

frames = []
axes   = []
hm     = nothing
for i in 1:n_sets
    ax = Axis(fig[1, i]; xlabel="dx [km]", ylabel="height [km]")
    frame = Observable(A_all[i][ih, :, 1]')
    hm = heatmap!(ax, dx, h[ih], frame; colormap=:turbo, colorrange=colorrange,
                  lowclip=:black, colorscale=log10)

    # Temperature label inside the panel
    text!(ax, 0.02, 0.96; text=base_folders[i].T_label, space=:relative,
          align=(:left, :top), color=:white)

    push!(frames, frame)
    push!(axes, ax)
end

# Shared axes, repeated y decorations hidden
linkaxes!(axes...)
for i in 2:n_sets
    hideydecorations!(axes[i]; grid=false)
end

Colorbar(fig[1, n_sets + 1], hm; label="Excitation rate ($field)")

# One time label for the whole figure
t_text = Observable("")
Label(fig[0, 1:n_sets], t_text; fontsize=16)

## Record
gif_file = "src/input/test_scripts/full_run/figures/12072026/CompareVolumeExcitationGIFS/$(field).gif"
mkpath(dirname(gif_file))

record(fig, gif_file, eachindex(ts); framerate=5) do k
    for i in 1:n_sets
        frames[i][] = A_all[i][ih, :, k]'
    end
    t_text[] = @sprintf("Volume excitation rate (%s), t = %.2f s", field, ts[k])
end
