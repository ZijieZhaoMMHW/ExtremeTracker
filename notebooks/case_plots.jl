using Dates

# Keep categorical identities stable across days and between panels.
const case_colors = ["#14756e","#d06032","#395b9a","#bf4574","#71569f","#bc891b",
    "#5f8534","#009ab3","#803535","#09689a","#ee9345","#297d60","#9b72bd",
    "#ce4763","#83ae47","#413888","#008694","#ab6a36","#637997"]
const ink = "#17364c"
const sea = "#f0f5f7"
case_dates(a) = Date(a.start) .+ Day.(0:size(a.mask,ndims(a.mask))-1)
shortday(x) = Dates.format(x, "d u")
refcase(name) = matread(joinpath(ROOT,"test","fixtures","case_$name.mat"))
function heading(fig,title,description)
    Label(fig[0,1:end], title; fontsize=23, font=:bold, color=ink, halign=:left)
    Label(fig[end+1,1:end],description; fontsize=14, color=ink, halign=:left)
end
function identities!(ax,x,y,z,n)
    heatmap!(ax,x,y,z;colormap=Makie.Categorical([sea;case_colors[1:n]]),colorrange=(-0.5,n+0.5))
end
function volume_overview(v,region)
    dates=case_dates(v)
    x = v.grid=="dateline" ? mod.(v.lon,360) : v.lon
    n = length(v.tracks)
    # Horizontal keys omit both the depth and time strides.
    h = mod1.(v.idx,prod(v.dims[1:end-2]))
    fig = Figure(size=(1110,525))
    ax=Axis(fig[1,1];xlabel="Longitude (°E)", ylabel="Latitude (°N)", title="A   Horizontal footprints", backgroundcolor=sea)
    if v.grid=="dateline"
        vlines!(ax,[180];linestyle=:dash,linewidth=1.5,color=:gray40)
    end
    sel = unique(i->(h[i],v.predicted[i]),eachindex(h))
    depthax=Axis(fig[1,2];xlabel="Date in 1995",ylabel="Layer center depth (m)",yreversed=true,
        xticks=dayticks(dates),title="B   Occupied depths",backgroundcolor=sea)
    for k=1:n
        group=filter(i->v.predicted[i]==k,sel)
        scatter!(ax,x[group],v.lat[group];marker=:circle,markersize=8,color=case_colors[k],
            label="Event $k  ·  $(length(v.tracks[k].day)) days")
        frames=unique(i->(v.day[i],v.z[i]),findall(==(k),v.predicted))
        scatter!(depthax,v.day[frames],v.depth[v.z[frames]];color=case_colors[k],
            marker=[:circle,:rect,:utriangle,:diamond][k],markersize=10)
    end
    Legend(fig[2,1:2],ax;orientation=:horizontal,framevisible=false)
    heading(fig,region,"Each dot marks an occupied center or a day and layer. Events can overlap in projection. Colors follow the computed tracks.")
    fig
end
dayticks(ds) = let t=unique(round.(Int,range(1,length(ds);length=5)))
    (t,shortday.(ds[t]))
end
function volume_history(v)
    dates=case_dates(v)
    k=argmax([sum(t.nvoxels) for t in v.tracks])
    keep=findall(==(k),v.predicted)
    t=v.tracks[k]
    side=v.grid=="llc" ? [c[3] for c in v.cells] : [c[1]<=360 ? 1 : 2 for c in v.cells]
    sides=sort(unique(side[keep]))
    @assert length(sides)==2
    names=v.grid=="llc" ? ["Tile $i" for i in sides] : ["East of 180°","West of 180°"]
    x=v.grid=="llc" ? v.lon : mod.(v.lon,360)
    fig=Figure(size=(1060,590))
    days=Int.(t.day)
    counts=[count(i->v.day[i]==d && side[i]==s,keep) for d in days,s in sides]
    @assert vec(sum(counts;dims=2))==t.nvoxels
    both=findall(vec(all(counts.>0;dims=2)))
    @assert !isempty(both)
    mid=both[argmax(vec(sum(counts[both,:];dims=2)))]
    moments=[1,clamp(mid,2,length(days)-1),length(days)]
    palette=["#126c8d","#cd612d"]
    for (j,slot) in enumerate(moments)
        d=days[slot]
        ax=Axis(fig[1,j];title="$(shortday(dates[d]))  ·  $(Int(t.nvoxels[slot])) voxels",
            xlabel="Longitude (°E)", ylabel=j==1 ? "Latitude (°N)" : "", backgroundcolor=sea)
        v.grid=="dateline" && vlines!(ax,[180];linestyle=:dash,color=ink)
        for (u,s) in enumerate(sides)
            points=unique(i->(x[i],v.lat[i]),filter(i->v.day[i]==d && side[i]==s,keep))
            scatter!(ax,x[points],v.lat[points];color=palette[u],markersize=10)
        end
        xlims!(ax,minimum(x[keep])-0.8,maximum(x[keep])+0.8)
        ylims!(ax,minimum(v.lat[keep])-0.45,maximum(v.lat[keep])+0.45)
    end
    ax=Axis(fig[2,1:3],ylabel="Occupied voxels",xticks=dayticks(dates[days]))
    for u=1:2
        barplot!(ax,1:length(days),counts[:,u];fillto=0,color=palette[u],label=names[u],
            dodge=fill(u,length(days)),n_dodge=2)
    end
    Legend(fig[3,1:3],ax;orientation=:horizontal,framevisible=false)
    heading(fig,"Event $k  /  one track on two sides of a boundary","Maps collapse depth. Bars count every occupied level at each center. All dates are in 1995.")
    fig
end
