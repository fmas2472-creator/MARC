function G = part16_gel_effect(p, xss, severities, scan, make_plots)
%PART16_GEL_EFFECT  Gel-effect (Trommsdorff) scenario on the nonlinear reactor: PI against MRAC.
%
%   Run after main_reactor:
%       gel_results = part16_gel_effect(p,X_linearization);
%
%   Both loops first settle on the setpoints. From t = 75 h the termination
%   constant kt is multiplied by the gel factor of part16_gel_factor.m
%   (Hui-Hamielec correlation times a severity), so kt falls when the
%   conversion rises. The controllers are not changed.
%
%   severities : cases that are simulated and plotted   (default [1 2 3])
%   scan       : extra cases for the tolerance table    (default [2.5 4 5])
%   make_plots : false = no figures                     (default true)

if nargin < 3 || isempty(severities)
    severities = [1 2 3];
end
if nargin < 4
    scan = [2.5 4 5];
end
if nargin < 5 || isempty(make_plots)
    make_plots = true;
end

src = which('part13_uncertainty_test');
assert(~isempty(src) && ~isempty(strfind(fileread(src),'part16_gel_factor')), ...
    'part13_uncertainty_test.m is not updated. Paste the Part 16 installer into the Command Window once.');

t_on    = 75;          % the gel effect starts here [h]
t_ramp  = 2;           % it is switched on over this time [h]
t_final = 225;         % end of the simulation [h]
T_run   = 5;           % temperature more than 5 K above the target = thermal runaway

par    = load('MRAC_parameters.mat','target','dQc_max');
target = par.target(:)';
names  = {'PI','MIT'};
pnames = {'PI','MRAC'};        % names in the figures

severities = unique(severities(:)');
all_sev    = unique([severities scan(:)']);
nS         = numel(all_sev);

G           = struct();
G.severity  = all_sev;
G.t_on      = t_on;
G.t_final   = t_final;
G.runaway   = false(nS,2);
G.t_runaway = nan(nS,2);
G.failed    = false(nS,2);
G.kt_drop   = nan(nS,2);        % reduction of kt at the end [%]
G.peak      = nan(nS,2,2);      % largest deviation from the target after the onset (with sign)
G.IAE       = nan(nS,2,2);      % integral of |output - target| after the onset
G.t_settle  = nan(nS,2,2);      % settling time after the onset, 5 % band
G.sat_Qc    = nan(nS,2);        % hours with the coolant valve on its limit after the onset
G.final_err = nan(nS,2,2);
G.conv_end  = nan(nS,2);        % monomer conversion at the end
G.sim       = cell(nS,2);       % time histories

for iS = 1:nS

    s = all_sev(iS);

    fprintf('\n############################################################\n');
    fprintf(' PART 16 - gel effect, severity %g (case %d of %d)\n',s,iS,nS);
    fprintf('############################################################\n');

    over               = struct();
    over.gel_mode      = 'correlation';
    over.gel_severity  = s;
    over.gel_final     = 1;
    over.gel_t_on      = t_on;
    over.gel_t_ramp    = t_ramp;
    over.gel_floor     = 0.05;
    over.t_final       = t_final;
    over.make_plots    = false;
    over.save_results  = false;
    over.verbose_every = 75;

    res = part13_uncertainty_test(p,xss,1,over);

    for jc = 1:2

        R = res(1,jc);
        if ~isfield(R,'x') || isempty(R.x) || ~isfield(R,'y') || isempty(R.y)
            G.failed(iS,jc) = true;      % the solver stopped before the end
            continue
        end

        t  = R.t(:);
        k  = find(t >= t_on);
        e  = [R.y(k,1)-target(1), R.y(k,2)-target(2)];
        tk = t(k);

        g = zeros(numel(t),1);
        X = zeros(numel(t),1);
        for j = 1:numel(t)
            [g(j),X(j)] = part16_gel_factor(over,t(j),R.x(j,:),p);
        end

        i_run = find(e(:,2) > T_run,1,'first');
        if ~isempty(i_run)
            G.runaway(iS,jc)   = true;
            G.t_runaway(iS,jc) = tk(i_run);
        end

        for ch = 1:2
            [~,i_pk]          = max(abs(e(:,ch)));
            G.peak(iS,jc,ch)  = e(i_pk,ch);
            G.IAE(iS,jc,ch)   = trapz(tk,abs(e(:,ch)));
            last_out          = find(abs(e(:,ch)) > 0.05*abs(target(ch)),1,'last');
            if isempty(last_out)
                G.t_settle(iS,jc,ch) = 0;
            elseif last_out < numel(tk)
                G.t_settle(iS,jc,ch) = tk(last_out)-t_on;
            end
            G.final_err(iS,jc,ch) = e(end,ch);
        end

        G.sat_Qc(iS,jc)   = trapz(tk,double(abs(R.u(k,2)-R.u_raw(k,2)) > 1e-6));
        G.kt_drop(iS,jc)  = 100*(1-g(end));
        G.conv_end(iS,jc) = X(end);

        G.sim{iS,jc} = struct('t',t,'y',R.y,'u',R.u,'g',g,'X',X);
    end
end

%% Summary

fprintf('\n================ PART 16 - GEL EFFECT SCENARIO ================\n');
fprintf('From t = %g h, kt is multiplied by the Hui-Hamielec gel factor (times the severity).\n',t_on);
fprintf('All values are taken after the onset. peak = largest deviation from the target,\n');
fprintf('ts = settling time after the onset [h] (5 %% band, NaN = not settled), satQc = hours on the valve limit.\n\n');
fprintf('%-8s %-4s %8s %9s %9s %8s %8s %7s %7s %7s %9s %9s  %s\n', ...
    'severity','ctrl','kt_drop','peak_eta','peak_T','IAE_eta','IAE_T','ts_eta','ts_T','satQc','fin_eta','fin_T','status');

for iS = 1:nS
    for jc = 1:2
        if G.failed(iS,jc)
            fprintf('%-8g %-4s %s\n',all_sev(iS),names{jc}, ...
                '   the solver stopped before the end (counted as runaway)');
        elseif G.runaway(iS,jc)
            fprintf('%-8g %-4s    RUNAWAY at t = %.1f h (temperature more than %g K above the target)\n', ...
                all_sev(iS),names{jc},G.t_runaway(iS,jc),T_run);
        else
            if all(isfinite(G.t_settle(iS,jc,:)))
                status = 'ok';
            else
                status = 'not settled';
            end
            fprintf('%-8g %-4s %7.1f%% %+9.4f %+9.4f %8.3f %8.3f %7.1f %7.1f %7.2f %+9.4f %+9.4f  %s\n', ...
                all_sev(iS),names{jc},G.kt_drop(iS,jc), ...
                G.peak(iS,jc,1),G.peak(iS,jc,2),G.IAE(iS,jc,1),G.IAE(iS,jc,2), ...
                G.t_settle(iS,jc,1),G.t_settle(iS,jc,2),G.sat_Qc(iS,jc), ...
                G.final_err(iS,jc,1),G.final_err(iS,jc,2),status);
        end
    end
end

bad = G.runaway | G.failed;
fprintf('\nLargest tested severity without runaway:');
for jc = 1:2
    i_bad = find(bad(:,jc),1,'first');
    if isempty(i_bad)
        fprintf('  %s = %g (no runaway in the tested cases)',names{jc},all_sev(end));
    elseif i_bad == 1
        fprintf('  %s = none',names{jc});
    else
        fprintf('  %s = %g',names{jc},all_sev(i_bad-1));
    end
end
fprintf('\n');

save('gel_effect_results.mat','G');      % results are on disk before the figures

%% Figures

if make_plots
    try
        nP    = numel(severities);
        t_win = [t_on-25 t_final];
        ylab  = {'Delta viscosity','Delta temperature'};

        figure('Name','Gel effect - outputs','Position',[60 60 330*nP 560]);
        for iP = 1:nP
            iS = find(all_sev == severities(iP),1);
            for ch = 1:2
                subplot(2,nP,(ch-1)*nP+iP);
                hold on
                lim = target(ch)*[1 1];
                h   = gobjects(0);
                lab = {};
                for jc = 1:2
                    S = G.sim{iS,jc};
                    if isempty(S)
                        continue
                    end
                    if jc == 1
                        h(end+1) = plot(S.t,S.y(:,ch),'r--','LineWidth',1.2); %#ok<AGROW>
                    else
                        h(end+1) = plot(S.t,S.y(:,ch),'b','LineWidth',1.3); %#ok<AGROW>
                    end
                    lab{end+1} = pnames{jc}; %#ok<AGROW>
                    if ~G.runaway(iS,jc)
                        in  = S.t >= t_win(1);
                        lim = [min(lim(1),min(S.y(in,ch))) max(lim(2),max(S.y(in,ch)))];
                    end
                end
                h(end+1)   = plot(t_win,target(ch)*[1 1],'k:','LineWidth',1.1); %#ok<AGROW>
                lab{end+1} = 'Target'; %#ok<AGROW>
                lim = lim+0.15*max(lim(2)-lim(1),0.02)*[-1 1];
                plot(t_on*[1 1],lim,'k--');
                hold off
                grid on
                xlim(t_win);
                ylim(lim);
                xlabel('Time (hours)');
                ylabel(ylab{ch});
                if G.runaway(iS,1)
                    title(sprintf('Gel severity %g (PI: runaway)',severities(iP)));
                else
                    title(sprintf('Gel severity %g',severities(iP)));
                end
                if iP == 1 && ch == 1
                    legend(h,lab,'Location','best');
                end
            end
        end

        figure('Name','Gel effect - inputs and gel factor','Position',[90 60 330*nP 700]);
        ulab = {'Delta Qi','Delta Qc','Gel factor g'};
        for iP = 1:nP
            iS = find(all_sev == severities(iP),1);
            for row = 1:3
                subplot(3,nP,(row-1)*nP+iP);
                hold on
                for jc = 1:2
                    S = G.sim{iS,jc};
                    if isempty(S)
                        continue
                    end
                    if row < 3
                        v = S.u(:,row);
                    else
                        v = S.g;
                    end
                    if jc == 1
                        plot(S.t,v,'r--','LineWidth',1.2);
                    else
                        plot(S.t,v,'b','LineWidth',1.3);
                    end
                end
                if row == 2
                    plot(t_win,par.dQc_max*[1 1],'k:','LineWidth',1.1);
                end
                hold off
                grid on
                xlim(t_win);
                xlabel('Time (hours)');
                ylabel(ulab{row});
                title(sprintf('Gel severity %g',severities(iP)));
                if iP == 1 && row == 1
                    legend(pnames,'Location','best');
                end
            end
        end
    catch ME
        fprintf(2,'[warn] figures skipped: %s\n',ME.message);
    end
end

fprintf('\nPart 16 finished. Results saved in gel_effect_results.mat\n');

end
