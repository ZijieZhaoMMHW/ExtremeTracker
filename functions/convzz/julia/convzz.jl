"""
    convzz(data, indices, ocean_mask)

NaN-ignoring unweighted neighborhood mean at nonzero ocean centers; other
centers remain NaN. Neighbor values are not additionally masked by ocean_mask.
"""
function convzz(data::AbstractMatrix,indices,ocean_mask)
    size(data)==size(indices)==size(ocean_mask) || throw(DimensionMismatch("grid shapes must match"))
    out=fill(NaN,size(data))
    for p in eachindex(data)
        active(ocean_mask[p]) || continue
        out[p]=nanmean(data[q] for q in indices[p])
    end
    out
end
