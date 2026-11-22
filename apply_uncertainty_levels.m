function apply_uncertainty_levels()
%APPLY_UNCERTAINTY_LEVELS  One-time edit of the project files.
%   1) Part 13 and Part 14 get a selectable uncertainty level (default 20 %).
%   2) part15_uncertainty_levels.m is created (runs +-10 %, +-15 % and +-20 %).
%   Run it once inside the project folder. Every file that changes is first
%   copied to the folder backup_before_uncertainty_levels.

bdir = 'backup_before_uncertainty_levels';
f13  = 'part13_uncertainty_test.m';
f14  = 'part14_stability_analysis.m';
f15  = 'part15_uncertainty_levels.m';
key  = 'factors=[1,0.8,1.2,0.8,1.2,0.8,1.2];';      % the line to replace, blanks removed

assert(exist(fullfile(pwd,f13),'file') == 2 && exist(fullfile(pwd,f14),'file') == 2, ...
    'Part 13 / Part 14 are not in the current folder. Go to the project folder first.');

tail = { ...
    'unc_pct = round(100*unc_level);'
    'factors = [1,1-unc_level,1+unc_level,1-unc_level,1+unc_level,1-unc_level,1+unc_level];'
    'case_names = {''Nominal'', ...'
    '    sprintf(''Ad -%d%%'',unc_pct),sprintf(''Ad +%d%%'',unc_pct), ...'
    '    sprintf(''Ap -%d%%'',unc_pct),sprintf(''Ap +%d%%'',unc_pct), ...'
    '    sprintf(''hA -%d%%'',unc_pct),sprintf(''hA +%d%%'',unc_pct)};'
    'fprintf(''Parameter uncertainty in this run: +-%d %%\n'',unc_pct);'};

head13 = { ...
    '% Uncertainty level: 20 % by default. Another level comes from outside,'
    '% for example cfg_override.unc_level = 0.10 (see part15_uncertainty_levels.m).'
    'unc_level = 0.20;'
    'if isfield(cfg,''unc_level'') && ~isempty(cfg.unc_level)'
    '    unc_level = cfg.unc_level;'
    'end'};

head14 = { ...
    '% Uncertainty level: 20 % by default. Another level: opts.unc_level = 0.10'
    'unc_level = 0.20;'
    'if isfield(opts,''unc_level'') && ~isempty(opts.unc_level)'
    '    unc_level = opts.unc_level;'
    'end'};

blk13 = [head13; tail];
blk14 = [head14; tail];

old_title = 'title(''Closed-loop poles for nominal and +-20% parameter cases'');';
new_title = 'title(sprintf(''Closed-loop poles for nominal and +-%d%% parameter cases'',unc_pct));';

%% 1) build the new texts first; nothing is written if a line is not found
t13  = read_bytes(f13);
t14  = read_bytes(f14);
do13 = isempty(strfind(t13,'unc_level'));
do14 = isempty(strfind(t14,'unc_level'));
n_edit = 0;

if do13
    [t13,n] = replace_line(t13,key,blk13);
    assert(n == 1,'%s: the line "factors = [1,0.8,1.2,...];" was found %d times. Nothing was changed.',f13,n);
    n_edit = n_edit+1;
end

if do14
    [t14,n] = replace_line(t14,key,blk14);
    assert(n == 1,'%s: the line "factors = [1,0.8,1.2,...];" was found %d times. Nothing was changed.',f14,n);
    n_edit = n_edit+1;
    if numel(strfind(t14,old_title)) == 1
        t14 = strrep(t14,old_title,new_title);
        n_edit = n_edit+1;
    end
end

%% 2) backups, then write
if exist(fullfile(pwd,bdir),'dir') ~= 7
    mkdir(bdir);
end
if do13
    backup_once(f13,bdir);
    write_bytes(f13,t13);
end
if do14
    backup_once(f14,bdir);
    write_bytes(f14,t14);
end
if exist(fullfile(pwd,f15),'file') == 2
    backup_once(f15,bdir);
end

src = part15_source();
txt = '';
for k = 1:numel(src)
    txt = [txt src{k} char([13 10])]; %#ok<AGROW>
end
write_bytes(f15,txt);

clear part13_uncertainty_test part14_stability_analysis part15_uncertainty_levels

fprintf('%d edits applied to Part 13 and Part 14 (0 = already applied before).\n',n_edit);
fprintf('%s written (%d lines).\n',f15,numel(src));
fprintf('Backups: folder %s\n',bdir);
fprintf('Next step: uncertainty_levels = part15_uncertainty_levels(p,X_linearization);\n');

end

%% ------------------------------------------------------------------
function txt = read_bytes(fname)
% the file as a row of bytes, so that the Persian comments stay untouched
fid = fopen(fname,'r');
assert(fid > 0,'Cannot open %s',fname);
txt = char(fread(fid,[1 inf],'*uint8'));
fclose(fid);
end

function write_bytes(fname,txt)
fid = fopen(fname,'w');
assert(fid > 0,'Cannot write %s',fname);
fwrite(fid,uint8(txt));
fclose(fid);
end

function backup_once(fname,bdir)
dst = fullfile(bdir,fname);
if exist(fullfile(pwd,dst),'file') ~= 2
    copyfile(fname,dst);
end
end

function [txt,n] = replace_line(txt,key,blk)
% Replace the one line that equals key (blanks ignored) by the lines in blk.
lf    = find(txt == char(10));
first = [1, lf+1];
last  = [lf-1, numel(txt)];
n     = 0;
hit   = 0;
for k = 1:numel(first)
    if strcmp(regexprep(txt(first(k):last(k)),'\s',''),key)
        n   = n+1;
        hit = k;
    end
end
if n ~= 1
    return
end
old = txt(first(hit):last(hit));
eol = '';
if old(end) == char(13)
    eol = char(13);                      % keep Windows line ends
end
ind = regexp(old,'^[ \t]*','match','once');
new = '';
for k = 1:numel(blk)
    new = [new ind blk{k} eol char(10)]; %#ok<AGROW>
end
txt = [txt(1:first(hit)-1) new(1:end-1) txt(last(hit)+1:end)];
end

%% ------------------------------------------------------------------
function src = part15_source()
src = { ...
    'function L = part15_uncertainty_levels(p, xss, levels, make_plots)'
    '%PART15_UNCERTAINTY_LEVELS  Part 13 and Part 14 repeated for several uncertainty levels.'
    '%'
    '%   Run after main_reactor:'
    '%       uncertainty_levels = part15_uncertainty_levels(p,X_linearization);'
    '%'
    '%   Optional inputs:'
    '%       levels     : uncertainty levels, default [0.10 0.15 0.20]'
    '%       make_plots : false = no figures (default true)'
    '%'
    '%   For every level Ad, Ap and hA are changed one at a time by -level and'
    '%   +level (seven cases with the nominal one), exactly as Part 13 does.'
    '%   The 20 % level is the standard run: it saves uncertainty_results.mat'
    '%   and draws the Part 14 figures. The other levels only add their results.'
    ''
    'if nargin < 3 || isempty(levels)'
    '    levels = [0.10 0.15 0.20];'
    'end'
    'if nargin < 4 || isempty(make_plots)'
    '    make_plots = true;'
    'end'
    ''
    '% Part 13 and Part 14 must know the uncertainty level option'
    'need = {''part13_uncertainty_test'',''part14_stability_analysis''};'
    'for k = 1:numel(need)'
    '    src = which(need{k});'
    '    assert(~isempty(src) && ~isempty(strfind(fileread(src),''unc_level'')), ...'
    '        ''%s.m has no unc_level option. Run apply_uncertainty_levels once.'',need{k});'
    'end'
    ''
    'levels      = unique(levels(:)'');'
    'assert(all(levels > 0 & levels < 1),''levels must be fractions, for example 0.10 for ten percent.'');'
    'par         = load(''MRAC_parameters.mat'',''target'');'
    'target      = par.target(:)'';'
    'settle_frac = 0.05;                      % same band as Part 13'
    'ctrl_names  = {''PI'',''MIT''};'
    'nL          = numel(levels);'
    'nC          = 7;'
    ''
    'L            = struct();'
    'L.levels     = levels;'
    'L.case_names = cell(nC,nL);'
    'L.IAE        = nan(nC,2,2,nL);           % (case, controller, output, level)'
    'L.t_settle   = nan(nC,2,2,nL);           % NaN = not settled within the horizon'
    'L.final_err  = nan(nC,2,2,nL);'
    'L.sat_Qc     = nan(nC,2,nL);             % hours with the coolant valve on its limit'
    'L.lam_mrac   = nan(nC,nL);               % slowest frozen-loop pole (Part 14)'
    'L.lam_pi     = nan(nC,nL);'
    'L.results    = cell(1,nL);'
    ''
    'for iL = 1:nL'
    ''
    '    lev         = levels(iL);'
    '    pct         = round(100*lev);'
    '    is_standard = abs(lev-0.20) < 1e-9;'
    ''
    '    fprintf(''\n############################################################\n'');'
    '    fprintf('' PART 15 - level %d of %d: parameter uncertainty +-%d %%\n'',iL,nL,pct);'
    '    fprintf(''############################################################\n'');'
    ''
    '    t_level     = tic;'
    '    figs_before = findall(0,''Type'',''figure'');'
    ''
    '    %% Part 13: nonlinear test, PI against MRAC'
    '    over               = struct();'
    '    over.unc_level     = lev;'
    '    over.make_plots    = make_plots;'
    '    over.save_results  = is_standard;'
    '    over.verbose_every = 50;'
    ''
    '    res = part13_uncertainty_test(p,xss,1:nC,over);'
    ''
    '    L.results{iL} = res;'
    ''
    '    % the level is added to the names of the new figures'
    '    try'
    '        figs_now = findall(0,''Type'',''figure'');'
    '        for k = 1:numel(figs_now)'
    '            if ~any(figs_before == figs_now(k))'
    '                set(figs_now(k),''Name'', ...'
    '                    sprintf(''%s (+-%d %%)'',get(figs_now(k),''Name''),pct));'
    '            end'
    '        end'
    '    catch'
    '        % figure names are cosmetic; the run goes on'
    '    end'
    ''
    '    for ic = 1:nC'
    '        L.case_names{ic,iL} = res(ic,1).scenario;'
    ''
    '        % ideal reference response: the PI run drives the model with the'
    '        % unchanged command, so its ym is the same for both controllers'
    '        ym_ideal = [];'
    '        if isfield(res(ic,1),''ym'') && ~isempty(res(ic,1).ym)'
    '            ym_ideal = res(ic,1).ym;'
    '        end'
    ''
    '        for jc = 1:2'
    '            R = res(ic,jc);'
    '            if ~isfield(R,''IAE'') || numel(R.IAE) < 2'
    '                continue                 % failed run: the values stay NaN'
    '            end'
    '            if isequal(size(ym_ideal),size(R.y))'
    '                L.IAE(ic,jc,:,iL) = trapz(R.t,abs(R.y-ym_ideal),1);'
    '            else'
    '                L.IAE(ic,jc,:,iL) = R.IAE(1:2);'
    '            end'
    '            L.final_err(ic,jc,:,iL) = R.final_error(1:2);'
    '            L.sat_Qc(ic,jc,iL)      = R.saturation(2);'
    '            for ch = 1:2'
    '                err_ch   = R.y(:,ch)-target(ch);'
    '                last_out = find(abs(err_ch) > settle_frac*abs(target(ch)),1,''last'');'
    '                if isempty(last_out)'
    '                    L.t_settle(ic,jc,ch,iL) = 0;'
    '                elseif last_out < numel(err_ch)'
    '                    L.t_settle(ic,jc,ch,iL) = R.t(last_out);'
    '                end'
    '            end'
    '        end'
    '    end'
    ''
    '    %% Part 14: frozen-loop poles with the final W of this level'
    '    Wc = cell(nC,1);'
    '    for ic = 1:nC'
    '        if isfield(res(ic,2),''W_final'') && numel(res(ic,2).W_final) == 8'
    '            Wc{ic} = reshape(res(ic,2).W_final,2,4);'
    '        end'
    '    end'
    '    k_fill = find(~cellfun(@isempty,Wc),1,''first'');'
    ''
    '    if ~isempty(k_fill)'
    '        for ic = 1:nC'
    '            if isempty(Wc{ic})'
    '                Wc{ic} = Wc{k_fill};'
    '            end'
    '        end'
    ''
    '        o14            = struct();'
    '        o14.unc_level  = lev;'
    '        o14.make_plots = make_plots && is_standard;'
    '        o14.sweep      = is_standard;'
    ''
    '        try'
    '            S = part14_stability_analysis(p,xss,Wc,o14);'
    '            if strcmp(S.case_names{2},sprintf(''Ad -%d%%'',pct))'
    '                L.lam_mrac(:,iL) = S.lam_mrac(:);'
    '                L.lam_pi(:,iL)   = S.lam_pi(:);'
    '            else'
    '                fprintf(2,[''[warn] part14_stability_analysis.m does not know the '' ...'
    '                    ''unc_level option. Its numbers are left out.\n'']);'
    '            end'
    '        catch ME'
    '            fprintf(2,''[warn] Part 14 failed for this level: %s\n'',ME.message);'
    '        end'
    '    end'
    ''
    '    fprintf(''\nLevel +-%d %% finished in %.1f minutes.\n'',pct,toc(t_level)/60);'
    'end'
    ''
    '%% Summary of all levels'
    ''
    'fprintf(''\n================ PART 15 - SUMMARY OF ALL LEVELS ================\n'');'
    'fprintf(''IAE against the ideal reference model | ts = settling time [h], 5 %% band, NaN = not settled\n'');'
    'fprintf(''satQc = hours with the coolant valve on its limit\n'');'
    ''
    'for iL = 1:nL'
    '    fprintf(''\n--- level +-%d %% ---\n'',round(100*levels(iL)));'
    '    fprintf(''%-10s %-4s %9s %9s %9s %9s %9s\n'', ...'
    '        ''case'',''ctrl'',''IAE_eta'',''IAE_T'',''ts_eta'',''ts_T'',''satQc'');'
    '    for ic = 1:nC'
    '        for jc = 1:2'
    '            fprintf(''%-10s %-4s %9.3f %9.3f %9.1f %9.1f %9.3f\n'', ...'
    '                L.case_names{ic,iL},ctrl_names{jc}, ...'
    '                L.IAE(ic,jc,1,iL),L.IAE(ic,jc,2,iL), ...'
    '                L.t_settle(ic,jc,1,iL),L.t_settle(ic,jc,2,iL), ...'
    '                L.sat_Qc(ic,jc,iL));'
    '        end'
    '    end'
    'end'
    ''
    'L.sum_IAE  = nan(nL,2,2);                % (level, controller, output)'
    'L.n_settle = nan(nL,2);                  % settled outputs out of 14'
    'L.sum_sat  = nan(nL,2);'
    ''
    'fprintf(''\n--- totals of the seven cases ---\n'');'
    'fprintf(''%-8s %-4s %11s %11s %9s %9s   %s\n'', ...'
    '    ''level'',''ctrl'',''sumIAE_eta'',''sumIAE_T'',''settled'',''satQc'',''slowest pole (min .. max)'');'
    ''
    'for iL = 1:nL'
    '    for jc = 1:2'
    '        iae_l = reshape(L.IAE(:,jc,:,iL),nC,2);'
    '        ts_l  = reshape(L.t_settle(:,jc,:,iL),nC,2);'
    '        sat_l = L.sat_Qc(:,jc,iL);'
    '        ok    = all(isfinite(iae_l),2);'
    ''
    '        L.sum_IAE(iL,jc,:) = sum(iae_l(ok,:),1);'
    '        L.n_settle(iL,jc)  = sum(isfinite(ts_l(:)));'
    '        L.sum_sat(iL,jc)   = sum(sat_l(ok));'
    ''
    '        if jc == 1'
    '            lam = L.lam_pi(:,iL);'
    '        else'
    '            lam = L.lam_mrac(:,iL);'
    '        end'
    ''
    '        fprintf(''+-%-2d %%   %-4s %11.2f %11.2f %4d / %-2d %9.2f   %.4f .. %.4f\n'', ...'
    '            round(100*levels(iL)),ctrl_names{jc}, ...'
    '            L.sum_IAE(iL,jc,1),L.sum_IAE(iL,jc,2), ...'
    '            L.n_settle(iL,jc),2*nC,L.sum_sat(iL,jc),min(lam),max(lam));'
    '    end'
    'end'
    ''
    '%% Figure: total IAE against the uncertainty level'
    ''
    'if make_plots && nL > 1'
    '    out_names = {''viscosity'',''temperature''};'
    '    figure(''Name'',''Uncertainty levels - total IAE'',''Position'',[80 80 860 380]);'
    '    for ch = 1:2'
    '        subplot(1,2,ch)'
    '        hb = bar(100*levels(:),[L.sum_IAE(:,1,ch) L.sum_IAE(:,2,ch)]);'
    '        set(hb(1),''FaceColor'',''r'');'
    '        set(hb(2),''FaceColor'',''b'');'
    '        grid on'
    '        xlabel(''Parameter uncertainty (+- %)'');'
    '        ylabel(''Sum of IAE over the seven cases'');'
    '        title([''Total IAE - '' out_names{ch}]);'
    '        if ch == 1'
    '            legend(''PI'',''MRAC'',''Location'',''northwest'');'
    '        end'
    '    end'
    'end'
    ''
    'save(''uncertainty_levels.mat'',''L'');'
    ''
    'fprintf(''\nPart 15 finished. Results saved in uncertainty_levels.mat\n'');'
    ''
    'end'};
end