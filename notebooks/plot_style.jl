# Default Makie fonts, inward ticks, and consistent framing across exports.
function tracker_theme()
    Theme(fontsize=22, backgroundcolor=:white, figure_padding=13,
        Axis=(titlealign=:left, titlefont=:bold, titlesize=25, titlegap=7,
            xlabelsize=22, ylabelsize=22, xticklabelsize=20, yticklabelsize=20,
            xlabelpadding=4, ylabelpadding=5, xticklabelpad=5, yticklabelpad=5,
            spinewidth=2.3, topspinevisible=true, rightspinevisible=true,
            xtickalign=1, ytickalign=1, xticksmirrored=true, yticksmirrored=true,
            xticksize=7, yticksize=7, xtickwidth=1.7, ytickwidth=1.7,
            xgridvisible=false, ygridvisible=false,
            xgridcolor=(:black,0.15), ygridcolor=(:black,0.15)),
        Colorbar=(size=16, ticklabelsize=19, labelsize=21, spinewidth=1.8,
            tickalign=1, tickwidth=1.3, ticksize=6, labelpadding=6),
        Legend=(labelsize=20, padding=(8,8,5,5), patchsize=(24,20),
            framecolor=:black, framewidth=1.5, colgap=18, rowgap=4))
end

panel(k, title) = "($(Char('a'+k-1))) $title"
function tidy!(fig; rows=13, cols=13)
    rowgap!(fig.layout, rows)
    colgap!(fig.layout, cols)
    fig
end

function outside!(ax,row,col,nrows)
    if row < nrows
        ax.xticklabelsvisible=false
        ax.xlabelvisible=false
    end
    if col > 1
        ax.yticklabelsvisible=false
        ax.ylabelvisible=false
    end
    ax
end

function degree_label(x,longitude)
    x = longitude ? mod(x+180,360)-180 : x
    abs(x)==180 && longitude && return "180°"
    suffix = x==0 ? "" : longitude ? (x>0 ? "E" : "W") : (x>0 ? "N" : "S")
    label = isinteger(x) ? string(abs(Int(x))) : string(abs(x))
    "$(label)°$suffix"
end
function geographic!(ax,x,y; row=1,col=1,nrows=1)
    ax.xticks=(collect(x), [degree_label(v,true) for v in x])
    ax.yticks=(collect(y), [degree_label(v,false) for v in y])
    ax.xlabelvisible=false
    ax.ylabelvisible=false
    outside!(ax,row,col,nrows)
end
function disk_axes!(ax;row=1,col=1,nrows=1)
    ax.xticks=-1:1:1
    ax.yticks=-1:1:1
    ax.xlabel="x / R"
    ax.ylabel="y / R"
    ax.backgroundcolor=:white
    outside!(ax,row,col,nrows)
end
function gridlines!(ax)
    ax.xgridvisible=true
    ax.ygridvisible=true
    ax
end
