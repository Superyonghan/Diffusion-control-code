function export_data
% Read original conservation logs, not the previously assembled MsZ_Qr.csv.
% MF/MO/MP are axisymmetric species inventories, not dimensional kg.
% Ms=MP/(MF+MO+MP): equivalent to mean 1-2*abs(Z-0.5) under
% the present s=1, infinite-rate, constant-liquid-density closure.
c=section_config; out=fullfile(c.sectionFolder,'data','matlab'); if ~exist(out,'dir'), mkdir(out); end
allCases=table;
for k=1:numel(c.ids)
    id=c.ids(k);
    source=fullfile(c.sectionFolder,'data',sprintf('MaT%d',id),'logs','chemistry_conservation.dat');
    lines=readlines(source);
    h=lines(startsWith(strtrim(lines),'# columns:'));
    assert(numel(h)==1,'Missing/ambiguous column header: %s',source);
    names=split(strtrim(extractAfter(h,'# columns:'))); names=names(:)';
    a=readmatrix(source,'FileType','text','CommentStyle','#');
    assert(size(a,2)==numel(names),'Header/data width mismatch');
    get=@(name) a(:,find(names==string(name),1));
    t=get('t_star'); keep=t<=c.maxTime+1e-9;
    time_s=get('t_phys_s'); mf=get('MF'); mo=get('MO'); mp=get('MP'); q=get('Q_release_J');
    assert(all(mf+mo+mp>0),'Nonpositive liquid inventory');
    ms=mp./(mf+mo+mp);
    T=table(time_s(keep),t(keep),ms(keep),q(keep),1000*q(keep),q(keep)/c.Qref_J, ...
        'VariableNames',{'time_s','t_star','Ms','Q_J','Q_mJ','Q_star'});
    assert(all(isfinite(T{:,:}),'all'),'Nonfinite exported data');
    assert(all(diff(T.t_star)>=0),'Nonmonotonic time');
    assert(all(diff(T.Q_J)>=-1e-8*max(1,max(abs(T.Q_J)))),'Q is not cumulative');
    writetable(T,fullfile(out,sprintf('MaT%d.csv',id)));
    T=addvars(T,repmat(id,height(T),1),repmat(str2double(c.labels{k}),height(T),1), ...
        'Before',1,'NewVariableNames',{'case_MaT_id','MaT_label'});
    allCases=[allCases;T]; %#ok<AGROW>
end
writetable(allCases,fullfile(out,'Ms_Q_all_cases.csv'));
fprintf('%s: exported %d rows; Q reference = %.12g J\n',c.section,height(allCases),c.Qref_J);
end
