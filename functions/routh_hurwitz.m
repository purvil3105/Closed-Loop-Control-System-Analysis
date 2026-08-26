function [stable, tbl, info] = routh_hurwitz(coeffs)
%ROUTH_HURWITZ  Build the Routh array and test closed-loop stability.
%
%   [STABLE, TBL, INFO] = ROUTH_HURWITZ(COEFFS) applies the Routh-Hurwitz
%   criterion to a characteristic polynomial whose coefficients are given
%   highest-power-first (the same ordering used by MATLAB's POLY/ROOTS).
%
%   Outputs
%     STABLE : logical, true only if every root lies in the open left-half
%              s-plane (i.e. the closed loop is asymptotically stable).
%     TBL    : the full Routh array (rows padded with zeros).
%     INFO   : struct with
%                .firstColumn  - first column of the array
%                .signChanges  - number of first-column sign changes,
%                                which equals the number of RHP roots
%                .rowOfZeros   - true if a complete row vanished, flagging
%                                a pair of poles on the imaginary axis
%                                (the marginal / oscillatory case).
%
%   The classic "epsilon" substitution is used when a single first-column
%   pivot is zero. A full row of zeros (auxiliary-polynomial case) is
%   detected and reported, but its auxiliary equation is not expanded here.
%
%   Example
%     routh_hurwitz([1 3 2 1.037])   % s^3+3s^2+2s+1.037  -> stable = true
%     routh_hurwitz([1 3 2 7.0])     % gain above 6       -> stable = false
%
%   See also POLY, ROOTS, POLE.

    coeffs = coeffs(:).';                       % ensure a row vector
    n      = numel(coeffs) - 1;                 % polynomial order
    nrows  = n + 1;
    ncols  = ceil((n + 1) / 2);
    tbl    = zeros(nrows, ncols);

    % --- seed the first two rows directly from the coefficients ----------
    evenTerms = coeffs(1:2:end);                % s^n, s^(n-2), ...
    oddTerms  = coeffs(2:2:end);                % s^(n-1), s^(n-3), ...
    tbl(1, 1:numel(evenTerms)) = evenTerms;
    tbl(2, 1:numel(oddTerms))  = oddTerms;

    info.rowOfZeros = false;
    epsPivot = 1e-9;                            % stand-in for a zero pivot

    % --- fill the remaining rows with the Routh recursion ----------------
    for r = 3:nrows
        above2 = tbl(r-2, :);                   % row two steps up
        above1 = tbl(r-1, :);                   % row directly above (pivot)

        if all(abs(above1) < epsPivot)
            info.rowOfZeros = true;             % marginal case -> flag it
            above1(1) = epsPivot;               % keep arithmetic finite
        elseif abs(above1(1)) < epsPivot
            above1(1) = epsPivot;               % lone zero pivot -> epsilon
        end

        for c = 1:ncols-1
            tbl(r, c) = (above1(1)*above2(c+1) - above2(1)*above1(c+1)) ...
                        / above1(1);
        end
    end

    % --- stability verdict from first-column sign changes ----------------
    firstCol            = tbl(:, 1);
    sgn                 = sign(firstCol);
    sgn(sgn == 0)       = 1;                     % residual zeros count as +
    info.firstColumn    = firstCol;
    info.signChanges    = sum(abs(diff(sgn)) > 0);   % = number of RHP roots

    stable = (info.signChanges == 0) && ~info.rowOfZeros;
end
