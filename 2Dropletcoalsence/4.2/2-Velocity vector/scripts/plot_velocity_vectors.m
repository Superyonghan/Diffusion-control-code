function plot_velocity_vectors(cases,times,makeMontage,tightZoom)
% Default: three cases at t*=3. All times: plot_velocity_vectors([0 300 900],[3 6 9]).
if nargin < 1 || isempty(cases), cases = [0 300 900]; end
if nargin < 2 || isempty(times), times = 3; end
if nargin < 3, makeMontage = true; end
if nargin < 4, tightZoom = true; end
assert(all(ismember(cases,[0 300 900])) && numel(cases)<=3,'Use MaT 0, 300 or 900.');
assert(all(ismember(times,[3 6 9])),'Available snapshots are t*=3, 6 and 9.');

root = fileparts(fileparts(mfilename('fullpath')));
out = fullfile(root,'figure');
vectors = fullfile(root,'data','vectors');
if ~isfolder(out), mkdir(out); end
if ~isfolder(vectors), mkdir(vectors); end
if tightZoom
    x = linspace(-0.50,0,901);
    z = linspace(-0.30,0.125,861);
    suffix = '';
else
    x = linspace(-0.70,0.70,901);
    z = linspace(-1.10,0.85,861);
    suffix = '_wide';
end

% Basilisk's 127 RGB samples, resampled to 256 colours.
i = (0:126).';
rgb = [min(i-46,143-i), min(i-14,111-i), min(i+18,79-i)]/32;
jetZ = interp1(linspace(0,1,127),max(0,min(1,rgb)),linspace(0,1,256));
mixture = {jetZ, 0:0.25:1, '$Z$'};
speed = {flipud(gray(256)), [0 0.2 0.4 0.6 0.72], '$|\mathbf{u}|\;(\mathrm{m\,s^{-1}})$'};
scaleBar([],fullfile(out,'Z_colorbar'),mixture{:});
scaleBar([],fullfile(out,'velocity_colorbar'),speed{:});

for t = times(:).'
    stem = sprintf('velocity_t%g%s',t,suffix);
    vtk = sprintf('zhang2016_tmeda_wfna_tstar%03dp0.vtk',t);
    if makeMontage
        sheet = canvas(15.5,6.2);
        scaleBar(sheet,[0.155 0.105 0.285 0.040],mixture{:});
        scaleBar(sheet,[0.590 0.105 0.285 0.040],speed{:});
    end
    for k = 1:numel(cases)
        name = sprintf('MaT%d',cases(k));
        file = fullfile(root,'data','VTK',name,vtk);
        [F,U,V,Z] = readFields(file,x,z);
        fig = canvas(5.5,5.25);
        ax = axes(fig,'Position',[0.015 0.015 0.970 0.875]);
        arrows = drawPanel(ax,x,z,F,U,V,Z,jetZ,speed{1},speed{2}(end));
        title(ax,sprintf('$Ma_T=%g$',cases(k)),'Interpreter','latex','FontSize',24, ...
            'FontName','Times New Roman','FontWeight','normal','Color','k');
        if makeMontage
            panel = copyobj(ax,sheet);
            panel.Position = [0.035+0.32*(k-1) 0.255 0.285 0.665];
            panel.Title.FontSize = 24;
        end
        stemCase = [stem '_' name];
        writetable(arrows,fullfile(vectors,[stemCase '.csv']));
        saveFigure(fig,fullfile(out,stemCase));
    end
    if makeMontage, saveFigure(sheet,fullfile(out,stem)); end
end
end

function [F,U,V,Z] = readFields(file,x,z)
% Read only the four point scalars used by this figure.
text = fileread(file);
xyz = reshape(block(text,'POINTS'),3,[]).';
r = xyz(:,1)-min(xyz(:,1));
h = xyz(:,2);
f = block(text,'SCALARS f');
u = block(text,'SCALARS u_x');
v = block(text,'SCALARS u_y');
m = block(text,'SCALARS mixture_fraction_vis');
[X,H] = meshgrid(x,z);
valid = isfinite(r) & isfinite(h);
flow = valid & isfinite(f) & isfinite(u) & isfinite(v);
sample = @(a,keep) scatteredInterpolant(r(keep),h(keep),a(keep),'linear','nearest');
field = sample(max(0,min(1,f)),flow);
F = max(0,min(1,field(abs(X),H)));
field.Values = u(flow);
U = sign(X).*field(abs(X),H);  % Only the radial velocity changes sign on reflection.
field.Values = v(flow);
V = field(abs(X),H);
field = sample(m,valid & isfinite(m));
Z = max(0,min(1,field(abs(X),H)));
end

function a = block(text,name)
header = ['(?m)^' name '[ \t]+[^\n]*\n(?:LOOKUP_TABLE[^\n]*\n)?'];
start = regexp(text,header,'end','once');
assert(~isempty(start),'Missing VTK block %s',name);
a = sscanf(text(start+1:end),'%f');
end

function arrows = drawPanel(ax,x,z,F,U,V,Z,jetZ,grayMap,vmax)
% Blend the gas to white across the f = 0.5 contour.
a = min(1,max(0,(F-0.45)/0.10));
a = a.*a.*(3-2*a);
rgb = ind2rgb(1+floor(255*Z),jetZ);
image(ax,x([1 end]),z([1 end]),a.*rgb+(1-a));
set(ax,'YDir','normal');
hold(ax,'on');
contour(ax,x,z,F,[0.5 0.5],'k','LineWidth',1.25);

% The CSV and quiver use exactly the same 23-by-25 sample grid.
inset = @(p,n) linspace(p(1)+0.02*(p(end)-p(1)),p(end)-0.02*(p(end)-p(1)),n);
xq = inset(x,23);
zq = inset(z,25);
[X,H] = meshgrid(xq,zq);
sample = @(a) interp2(x,z,a,X,H,'linear',0);
u = sample(U);
v = sample(V);
m = sample(Z);
s = hypot(u,v);
keep = isfinite(s) & s>1e-10 & sample(F)>=0.5;
arrows = table(X(keep),H(keep),m(keep),u(keep),v(keep),s(keep), ...
    'VariableNames',{'x','z','Z','u_x','u_y','speed'});

scale = 1.55*min(xq(2)-xq(1),zq(2)-zq(1))/vmax;
bin = floor(31*min(1,s/vmax));
for b = unique(bin(keep)).'
    q = keep & bin==b;
    quiver(ax,X(q),H(q),scale*u(q),scale*v(q),0,'Color',grayMap(1+round(255*b/31),:), ...
        'LineWidth',1.25,'MaxHeadSize',1.20);
end
axis(ax,[x([1 end]) z([1 end])]);
axis(ax,'equal','off');
end

function scaleBar(fig,pos,map,ticks,label)
standalone = isempty(fig);
if standalone
    stem = pos;
    fig = canvas(5.5,1.35);
    pos = [0.07 0.68 0.86 0.20];
end
ax = axes(fig,'Position',pos);
limits = ticks([1 end]);
imagesc(ax,limits,[0 1],repmat(linspace(0,limits(2),1024),12,1),limits);
set(ax,'YTick',[],'XLim',limits,'XTick',ticks,'FontName','Times New Roman', ...
    'FontSize',15,'LineWidth',1.1,'TickDir','out','Box','on','XColor','k','YColor','k');
colormap(ax,map);
xlabel(ax,label,'Interpreter','latex','FontName','Times New Roman','FontSize',18);
if standalone, saveFigure(fig,stem); end
end

function fig = canvas(w,h)
fig = figure('Visible','off','Color','w','Units','inches','Position',[1 1 w h]);
end

function saveFigure(fig,stem)
exportgraphics(fig,[stem '.png'],'Resolution',600,'BackgroundColor','white');
exportgraphics(fig,[stem '.pdf'],'ContentType','vector','BackgroundColor','white');
close(fig);
fprintf('Saved %s.png and .pdf\n',stem);
end
