using Serialization, Plots, LaTeXStrings

d = deserialize("cache/radiative-transfer/rt_a1.002_i60.0_h3.33_A0.0_al0.0_l01.0_rin0.833_w512_-15to15_-15to15.jls")
img = replace(d.img, NaN => 0.0)

γ = 3.0                          

heatmap(
    d.α, d.β, img_disp;
    c = :afmhot,
    clims = (0.0, 1.0),          
    aspect_ratio = 1,
    xlims = (-8, 8),
    ylims = (-8, 8),
    xlabel = L"x\;[r_g]",
    ylabel = L"y\;[r_g]",
    fontfamily = "Computer Modern",
    framestyle = :box,
    grid = false,
)