using SymmetricPositiveInteriorCubatures, PlotlyJS

T = Float64
exp = false
# exp_trans_param = T(0.01)

# integrand 
a = 15
b = 5
c = 15
function integrand(node::Vector{T}) where {T}
    @assert (length(node) == 3)

    x, y, z = node
    return cos(a * x + b * y + c * z)
end
exact_integral::T = (8 * sin(a) * sin(b) * sin(c)) / (a * b * c)

min_n = 10
max_n = 20

colors = ["red", "green", "blue", "brown"]
color_idx = 1

layout = Layout(
    plot_bgcolor="white",
    paper_bgcolor="white",
    autosize=false,
    width=900,
    height=500,
    xaxis=attr(
        title="Number of mesh elements",
        tickvals=[6 * i^3 for i = min_n+2:2:max_n],
        ticktext=["6×$(i)³" for i = min_n+2:2:max_n],
        linecolor="black",
        showgrid=true,
        gridcolor="lightgray",
        tickfont=attr(color="black", size=20),
        titlefont=attr(color="black", size=24)
    ),
    yaxis=attr(
        title="Convergence rate",
        range=[10, 15],
        tickvals=10:15,
        # type="log",
        # tickvals=[1 / (10^i) for i = 16:-2:0],
        # ticktext=["10<sup>$i<sup>" for i = -16:2:0],
        linecolor="black",
        showgrid=true,
        gridcolor="lightgray",
        tickfont=attr(color="black", size=20),
        titlefont=attr(color="black", size=28)
    ),
    legend=attr(x=0.98, y=0.98, xanchor="right", yanchor="top", font=attr(size=24))
)

traces = PlotlyJS.AbstractTrace[]

# plt = plot(
#     title="", xlabel="Number of mesh elements", ylabel="Convergence rate",
#     xticks=([6 * i^3 for i = min_n:2:max_n], ["6×$(i)³" for i = min_n:2:max_n]),
#     yticks=10:20, ylims=(10, 15),
#     guidefontsize=14, tickfontsize=12, legendfontsize=12,
#     legend=:topright
# )
# plt = plot(title="", xlabel="number of mesh elements", ylabel="absolute error",
#     legend=:topright, xticks=([6 * i^3 for i = min_n:2:max_n], ["6×$(i)³" for i = min_n:2:max_n]))

for degree = 8:11
    global color_idx
    errors = Vector{T}()
    partitions = Vector{Int}()
    rate = []
    for n = min_n:max_n
        cub = get_cubature_pyr(
            T,
            degree,
            joinpath(
                @__DIR__,
                "..",
                "data",
                "results",
                "pyr",
                "compact"
            ),
            exp
        )
        approx_integral = integral_mesh(cub, integrand, n, n, n)

        push!(errors, abs((exact_integral - approx_integral)))
        push!(partitions, T(6 * n^3))

        min_n < n ? push!(rate, log10(errors[n-min_n] / errors[n-min_n+1]) / log10(n / (n - 1))) : nothing
    end

    trace = scatter(
        x=partitions[2:end],
        y=rate,
        mode="lines+markers",
        name="degree $degree",
        marker=attr(symbol="square", color=colors[color_idx], size=8),
        line=attr(width=2, color=colors[color_idx]),
    )
    color_idx += 1

    push!(traces, trace)

    # plt = plot!(partitions[2:end], rate; label="degree = $degree",
    #     marker=:circle, linewidth=2)
    # plt = plot!(partitions, errors; label="degree = $degree",
    #     marker=:circle, linewidth=2, yscale=:log10)
end

plt = plot(traces, layout)

display(plt)

# savefig(
#     plt,
#     joinpath(
#         @__DIR__,
#         "pyr",
#         "pyr-mesh-a$(a)b$(b)c$(c).pdf"
#     );
#     width=900,
#     height=500
# )