function [K, clPoles, out] = design_P_gain(G, zetaTarget)
%DESIGN_P_GAIN  Proportional gain for a target dominant damping ratio.
%
%   [K, CLPOLES, OUT] = DESIGN_P_GAIN(G, ZETATARGET) returns the proportional
%   gain K for the unity-feedback loop  T(s) = feedback(K*G, 1)  at which the
%   DOMINANT complex-conjugate closed-loop pole pair (the pair closest to the
%   imaginary axis) has damping ratio equal to ZETATARGET.
%
%   Geometrically this is the gain read off the point where the root locus
%   crosses the constant-damping ray  s = wn*(-zeta +/- j*sqrt(1-zeta^2)).
%   Doing it programmatically makes the design fully reproducible -- there is
%   no interactive mouse-clicking (contrast rlocfind), so the same K comes out
%   every run.
%
%   OUT is a struct with the dominant pole pair (.dominantPoles), its natural
%   frequency (.wn) and the achieved damping (.zeta).
%
%   See also FEEDBACK, POLE, RLOCUS, FZERO.

    % Objective: zero when the dominant damping equals the target.
    dampErr = @(K) zetaTarget - dominant_damping(G, K);

    % 1) Coarse logarithmic sweep to bracket the first sign change, searching
    %    only up to the gain that pushes the poles onto the jw axis.
    Kmax   = jw_axis_gain(G);
    Ksweep = logspace(-2, log10(Kmax), 400);
    fvals  = arrayfun(dampErr, Ksweep);
    idx    = find(fvals(1:end-1) .* fvals(2:end) < 0, 1, 'first');
    if isempty(idx)
        error('design_P_gain:noCrossing', ...
              'No stable gain yields damping = %.3f for this plant.', zetaTarget);
    end

    % 2) Refine to the exact crossing with a bracketed root finder.
    K = fzero(dampErr, [Ksweep(idx), Ksweep(idx+1)]);

    % 3) Report the resulting closed-loop poles and dominant-pair data.
    clPoles                 = pole(feedback(K*G, 1));
    [out.zeta, out.wn, out.dominantPoles] = dominant_info(clPoles);
end

% ------------------------------------------------------------------------
function z = dominant_damping(G, K)
    z = dominant_info(pole(feedback(K*G, 1)));
end

function [zeta, wn, dpair] = dominant_info(p)
%DOMINANT_INFO  Damping/frequency of the complex pole nearest the jw axis.
    cplx = p(abs(imag(p)) > 1e-6);          % keep the oscillatory poles
    if isempty(cplx)
        zeta = 1; wn = NaN; dpair = [];     % over-damped: no complex pair
        return
    end
    cplx      = cplx(imag(cplx) > 0);       % one representative per pair
    [~, k]    = max(real(cplx));            % dominant = largest real part
    s         = cplx(k);
    wn        = abs(s);
    zeta      = -real(s) / wn;
    dpair     = [s; conj(s)];
end

function Kmax = jw_axis_gain(G)
%JW_AXIS_GAIN  Smallest gain for which a closed-loop pole reaches the jw axis.
%   The dominant real part is not monotonic in K (it dips at the breakaway
%   point before climbing back), so we look for the genuine crossing into the
%   right-half plane, max(real(pole)) >= 0, rather than a near-zero threshold.
    Ks = logspace(-2, 4, 600);
    maxRealPart = arrayfun(@(K) max(real(pole(feedback(K*G, 1)))), Ks);
    i = find(maxRealPart >= 0, 1, 'first');
    if isempty(i)
        Kmax = 1e4;                     % plant stays stable for all gains
    else
        Kmax = Ks(i);
    end
end
