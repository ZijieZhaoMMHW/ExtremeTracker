function example_panel(ax,number,heading,lon,lat,hideX,hideY)
% Style this axes only, with MATLAB's default font and optional degree ticks.
set(ax,'FontSize',16,'LineWidth',1.8,'Box','on','TickDir','in',...
    'Layer','top','XColor','k','YColor','k','ZColor','k','GridAlpha',.15);
if number>0
    heading=sprintf('(%c) %s','a'+number-1,heading);
end
% A figure annotation stays above the frame even for rotated 3-D axes.
fig=ancestor(ax,'figure');
pos=ax.Position;
if number==0
    annotation(fig,'textbox',[pos(1) pos(2)+pos(4)+.008 pos(3) 40/fig.Position(4)],...
        'String',heading,'FontSize',19,'FontWeight','bold','VerticalAlignment','bottom',...
        'EdgeColor','none','Margin',0,'Interpreter','none');
else
    text(ax,'String',heading,'Units','normalized','Position',[0 1.025 0],...
        'FontSize',19,'FontWeight','bold','VerticalAlignment','bottom',...
        'Clipping','off','Interpreter','none');
end
if nargin>=5
    set(ax,'XTick',lon,'XTickLabel',degrees(mod(lon+180,360)-180,'W','E'),...
        'YTick',lat,'YTickLabel',degrees(lat,'S','N'));
end
if nargin>=6 && hideX, ax.XTickLabel=[]; end
if nargin>=7 && hideY, ax.YTickLabel=[]; end
end

function names=degrees(ticks,negative,positive)
names=cell(size(ticks));
for k=1:numel(ticks)
    suffix='';
    if ticks(k)<0 && ticks(k)>-180, suffix=negative; end
    if ticks(k)>0 && ticks(k)<180, suffix=positive; end
    names{k}=sprintf('%g%c%s',abs(ticks(k)),176,suffix);
end
end
