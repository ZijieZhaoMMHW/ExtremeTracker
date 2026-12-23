function bar=example_scale(ax,label)
% Use the reserved margin without shrinking the rightmost map.
last=ax(end,end);
pos=last.Position;
drawnow;
bar=colorbar(last);
last.Position=pos;
fig=ancestor(last,'figure');
width=fig.Position(3);
bar.Units='normalized';
bar.Position=[pos(1)+pos(3)+18/width pos(2) 16/width ...
    ax(1,1).Position(2)+ax(1,1).Position(4)-pos(2)];
bar.FontSize=15;
bar.LineWidth=1.5;
bar.Color='k';
drawnow;
bar.Label.String=label;
bar.Label.FontSize=16;
end
