function [g, X] = part16_gel_factor(c, t, x, p)
%PART16_GEL_FACTOR  Gel (Trommsdorff) effect: factor g that multiplies the termination constant kt.
%
%   kt_eff = g*kt ,  0 < g <= 1
%
%   c.gel_mode = 'correlation'
%       Hui and Hamielec (1972) correlation for styrene:
%           g  = exp(-2*s*(A1*X + A2*X^2 + A3*X^3))
%           A1 = 2.57 - 5.05e-3*T ,  A2 = 9.56 - 1.76e-2*T ,  A3 = -3.03 + 7.85e-3*T    (T in K)
%       X = monomer conversion, s = c.gel_severity
%       (s = 1 is the published correlation, larger values are a stress test).
%   c.gel_mode = 'step'
%       g = c.gel_final (a fixed drop of kt that does not depend on the state).
%
%   The effect is blended in between c.gel_t_on and c.gel_t_on + c.gel_t_ramp [h].
%   g is not allowed below c.gel_floor (default 0.05), so that the model
%   stays solvable after a thermal runaway.

x   = real(x(:));
Min = p.Mf*p.Qm_bar/(p.Qi_bar+p.Qs_bar+p.Qm_bar);     % monomer concentration of the mixed feed
X   = min(max(1-x(2)/Min,0),0.99);                     % monomer conversion
T   = x(3);

g_floor = 0.05;
if isfield(c,'gel_floor') && ~isempty(c.gel_floor)
    g_floor = c.gel_floor;
end

if strcmpi(c.gel_mode,'step')
    g_on = c.gel_final;
else
    A1   = 2.57-5.05e-3*T;
    A2   = 9.56-1.76e-2*T;
    A3   = -3.03+7.85e-3*T;
    g_on = exp(-2*c.gel_severity*(A1*X+A2*X^2+A3*X^3));
end
g_on = min(max(g_on,g_floor),1);

r = min(max((t-c.gel_t_on)/max(c.gel_t_ramp,1e-6),0),1);   % 0 before the onset, 1 after the ramp
g = 1-r*(1-g_on);

end
