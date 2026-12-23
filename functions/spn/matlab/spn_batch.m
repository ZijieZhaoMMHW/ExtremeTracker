function spn_batch(input_file,output_file)
% Restore the source's positional struct fields after MAT.jl serialization.
s=load(input_file);
tracks=orderfields(s.tracks,{'day','xloc','yloc','ori_day','ori_order','split_num','split_day'});
[radius,daily,normalized,x,y]=spn_reference(tracks,s.lon,s.lat,s.data,s.flag,s.factor,s.res,'linear',s.buffer);
save(output_file,'radius','daily','normalized','x','y','-v7.3');
end
