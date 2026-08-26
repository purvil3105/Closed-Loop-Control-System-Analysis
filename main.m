%% Closed-Loop Control System Analysis using MATLAB
%  ------------------------------------------------------------------------
%  Proportional (P) controller design and analysis for a unity-feedback loop
%  using the root-locus method.
%
%  Plant:   G(s) = 1 / [ s (s + 1) (s + 2) ]        (Type-1, third order)
%
%  The script walks through six stages. Run it top-to-bottom, or use the
%  section ("%%") breaks to step through one topic at a time:
%
%     1. System model & design specification
%     2. Open-loop analysis        (poles, zeros, step response)
%     3. Root-locus design         (choose K for a target damping ratio)
%     4. Closed-loop analysis      (step response, transient metrics, poles)
%     5. Stability analysis        (Routh-Hurwitz, gain range, jw crossing)
%     6. Summary + save all figures
%
%  Requires: Control System Toolbox.
%  Author:   <your name here>            (original work; see README)
%  ------------------------------------------------------------------------

clear; clc; close all;
addpath('functions');                 % routh_hurwitz.m, design_P_gain.m
figDir = 'figures';
if ~exist(figDir, 'dir'); mkdir(figDir); end


%% 1. System model & design specification
%  ------------------------------------------------------------------------
%  A single Laplace variable makes the transfer function read like the maths.
s = tf('s');
G = 1 / ( s * (s + 1) * (s + 2) );     % open-loop plant (no controller yet)

disp('Open-loop plant  G(s):');  G      %#ok<NOPTS>

%  Design target ----------------------------------------------------------
%  Specification: percent overshoot <= 20 %% for a step command.
%  For a dominant 2nd-order pair,  %OS = 100*exp(-pi*zeta/sqrt(1-zeta^2)).
%  Solving %OS = 20 %% gives zeta >= 0.456; we pick zeta = 0.5 for margin
%  (which predicts %OS ~ 16 %%).
OS_spec   = 20;                                        % percent
zeta_min  = -log(OS_spec/100) / sqrt(pi^2 + log(OS_spec/100)^2);
zetaStar  = 0.5;                                       % chosen design damping
fprintf('\nSpec: %%OS <= %g%%  ->  requires zeta >= %.3f. Design zeta = %.2f\n', ...
        OS_spec, zeta_min, zetaStar);


%% 2. Open-loop analysis
%  ------------------------------------------------------------------------
%  Poles/zeros first -- they set the shape of everything that follows.
olPoles = pole(G);
olZeros = zero(G);
fprintf('\nOpen-loop poles: %s\n', mat2str(round(olPoles,4)));
fprintf('Open-loop zeros: %s\n', ternary(isempty(olZeros),'none', mat2str(olZeros)));

% Pole-zero map ----------------------------------------------------------
figure('Name','Open-loop pole-zero map','Color','w');
pzmap(G); grid on; title('Open-Loop Pole-Zero Map:  G(s) = 1/[s(s+1)(s+2)]');
print(gcf, fullfile(figDir,'01_open_loop_pzmap.png'), '-dpng', '-r150');

% Open-loop step response ------------------------------------------------
% The pole at the origin is a pure integrator, so the OPEN-loop step
% response grows without bound. That is precisely why we must close the
% loop -- an uncontrolled plant cannot hold a set-point.
figure('Name','Open-loop step response','Color','w');
step(G, 10); grid on;
title('Open-Loop Step Response - unbounded (integrator at s = 0)');
print(gcf, fullfile(figDir,'02_open_loop_step.png'), '-dpng', '-r150');


%% 3. Root-locus design of the proportional gain K
%  ------------------------------------------------------------------------
%  As K increases, the closed-loop poles trace the root locus. We want the
%  gain at which the dominant branch crosses the constant-zeta = 0.5 ray.
%
%  design_P_gain() finds that gain numerically (reproducible, no rlocfind
%  mouse-clicking). For THIS plant it can also be found in closed form:
%     char. eq.  s^3 + 3s^2 + 2s + K = 0
%     force (s^2 + 2*zeta*wn*s + wn^2)(s + p) with zeta = 0.5  ->  wn = 2/3,
%     p = 7/3, so K = wn^2 * p = 1.037 (the two agree -- a nice cross-check).
[K, clPoles, dom] = design_P_gain(G, zetaStar);
K_analytic = (2/3)^2 * (7/3);

fprintf('\nDesigned proportional gain  K = %.4f  (closed form = %.4f)\n', ...
        K, K_analytic);
fprintf('Dominant poles: %s  ->  zeta = %.3f, wn = %.3f rad/s\n', ...
        mat2str(round(dom.dominantPoles,4)), dom.zeta, dom.wn);

% Root-locus plot with the design point highlighted ---------------------
figure('Name','Root locus','Color','w');
rlocus(G); hold on; grid on;
sgrid(zetaStar, 0);                    % draw the constant zeta = 0.5 ray
dp = dom.dominantPoles;
hDesign = plot(real(dp), imag(dp), 'kp', 'MarkerSize',12, 'MarkerFaceColor','y');
title(sprintf('Root Locus of K\\cdot G(s)   (design point at K = %.3f)', K));
legend(hDesign, sprintf('design poles, \\zeta = %.1f', zetaStar), 'Location','southwest');
axis([-3.4 0.7 -2.6 2.6]);
print(gcf, fullfile(figDir,'03_root_locus.png'), '-dpng', '-r150');


%% 4. Closed-loop time-domain analysis
%  ------------------------------------------------------------------------
T = feedback(K*G, 1);                  % closed-loop transfer function C/R
disp('Closed-loop transfer function  T(s):');  T   %#ok<NOPTS>

% Transient-response metrics (MATLAB measures them off the actual response)
S = stepinfo(T);
fprintf('\n--- Closed-loop step performance (measured) ---\n');
fprintf('  Rise time     : %6.3f s\n', S.RiseTime);
fprintf('  Peak time     : %6.3f s\n', S.PeakTime);
fprintf('  %% Overshoot   : %6.2f %%\n', S.Overshoot);
fprintf('  Settling time : %6.3f s (2%% band)\n', S.SettlingTime);
fprintf('  Steady state  : %6.3f  (final value)\n', dcgain(T));

% 2nd-order predictions from the dominant pair, for comparison -----------
wn = dom.wn;  z = dom.zeta;
OS_pred = 100*exp(-pi*z/sqrt(1-z^2));
Ts_pred = 4/(z*wn);
fprintf('  (dominant-pole prediction: %%OS = %.1f%%, Ts = %.1f s)\n', OS_pred, Ts_pred);

% Closed-loop step response ---------------------------------------------
figure('Name','Closed-loop step response','Color','w');
step(T, 25); grid on;
title(sprintf('Closed-Loop Step Response  (K = %.3f, \\zeta \\approx 0.5)', K));
print(gcf, fullfile(figDir,'04_closed_loop_step.png'), '-dpng', '-r150');

% Effect of the gain: sweep K to show overshoot grow toward instability --
figure('Name','Gain sweep','Color','w'); hold on; grid on;
Ksweep = [0.385, K, 3, 6];             % breakaway, design, lightly damped, critical
labels = strings(1,numel(Ksweep));
for i = 1:numel(Ksweep)
    step(feedback(Ksweep(i)*G, 1), 30);
    labels(i) = sprintf('K = %.3f', Ksweep(i));
end
title('Effect of Proportional Gain K on the Closed-Loop Response');
legend(labels, 'Location','northeast');
print(gcf, fullfile(figDir,'05_gain_sweep.png'), '-dpng', '-r150');

% Closed-loop pole-zero map ---------------------------------------------
figure('Name','Closed-loop pole-zero map','Color','w');
pzmap(T); grid on; sgrid(zetaStar, 0);
title(sprintf('Closed-Loop Pole-Zero Map  (K = %.3f)', K));
print(gcf, fullfile(figDir,'06_closed_loop_pzmap.png'), '-dpng', '-r150');


%% 5. Stability analysis (Routh-Hurwitz)
%  ------------------------------------------------------------------------
%  Characteristic polynomial of the closed loop:  s^3 + 3s^2 + 2s + K.
%  routh_hurwitz() returns the full array and the stability verdict.
charPoly = [1 3 2 K];
[isStable, routhTbl, rInfo] = routh_hurwitz(charPoly);

fprintf('\n--- Routh-Hurwitz test at K = %.3f ---\n', K);
disp('Routh array:'); disp(routhTbl);
fprintf('First-column sign changes (= RHP roots): %d\n', rInfo.signChanges);
fprintf('Closed loop is %s at K = %.3f.\n', ternary(isStable,'STABLE','UNSTABLE'), K);

%  Symbolic first column is [1; 3; (6-K)/3; K], so the loop is stable for
%  0 < K < 6. Confirm the critical gain and the jw-axis crossing frequency.
Kcritical = 6;
wCross    = sqrt(2);                                   % from 3*s^2 + K = 0 at K=6
fprintf('\nStability range from the Routh conditions:  0 < K < %g\n', Kcritical);
fprintf('At K = %g the poles sit on the jw axis at s = +/- j%.4f rad/s.\n', ...
        Kcritical, wCross);
fprintf('Design gain K = %.3f is well inside the stable range (margin x%.1f).\n', ...
        K, Kcritical/K);

% Sanity check: sweep K and confirm the sign of max(real(pole)) flips at 6
figure('Name','Stability boundary','Color','w');
step(feedback(Kcritical*G, 1), 40); grid on;
title(sprintf('Marginal Stability at K = %g  (sustained oscillation, \\omega = \\surd2)', ...
      Kcritical));
print(gcf, fullfile(figDir,'07_stability_Kcritical.png'), '-dpng', '-r150');


%% 6. Summary
%  ------------------------------------------------------------------------
fprintf('\n==================  DESIGN SUMMARY  ==================\n');
Metric = ["Proportional gain K"; "Dominant zeta"; "Natural freq wn (rad/s)"; ...
          "Percent overshoot (%)"; "Settling time Ts (s)"; "Peak time Tp (s)"; ...
          "Steady-state value"; "Stable gain range"];
Value  = [string(sprintf('%.3f', K)); string(sprintf('%.3f', dom.zeta)); ...
          string(sprintf('%.3f', dom.wn)); string(sprintf('%.2f', S.Overshoot)); ...
          string(sprintf('%.2f', S.SettlingTime)); string(sprintf('%.2f', S.PeakTime)); ...
          string(sprintf('%.3f', dcgain(T))); string(sprintf('0 < K < %g', Kcritical))];
disp(table(Metric, Value));
fprintf('Figures written to:  %s%s\n', figDir, filesep);
fprintf('=====================================================\n');


%% ---- local helper -------------------------------------------------------
function out = ternary(cond, a, b)
%TERNARY  Inline conditional used only for tidy console messages.
    if cond, out = a; else, out = b; end
end
