function L = ev_meta_lib()
%EV_META_LIB  Meta-analytic estimators for the EV charging infrastructure review.
%
%   L = EV_META_LIB() returns a struct of function handles implementing the
%   random-effects meta-analytic machinery used in:
%
%     T. G. Alghamdi, "Comprehensive Review of Electric Vehicle Charging and
%     Discharging Infrastructures and Management Systems in Smart Cities",
%     Energies (MDPI), Section 3 (Meta-Analysis).
%
%   Every estimator is implemented from first principles in base MATLAB.  No
%   toolbox is required: the normal, chi-square and Student t distribution
%   functions are built from ERF, ERFCINV, GAMMAINC and BETAINC, which ship
%   with core MATLAB.
%
%   Verified compatible with MATLAB R2018a (9.4).  No function introduced
%   after R2018a is used anywhere in this file.
%
%   Estimators provided
%   -------------------
%     ftDoubleArcsine    Freeman-Tukey double-arcsine transform of a proportion
%     ftBackTransform    Barendregt-Doi harmonic-mean back-transform
%     dersimonianLaird   DerSimonian-Laird random-effects pooling
%     heterogeneity      Cochran Q, I^2, tau^2, H
%     predictionInterval Higgins-Thompson-Spiegelhalter prediction interval
%     eggerTest          Egger regression test for funnel-plot asymmetry
%     subgroupTest       Q-between test for subgroup differences
%     hozoSD             Hozo range-to-SD imputation
%     normcdf_, norminv_, chi2cdf_, tcdf_   distribution helpers
%
%   Author : Turki G. Alghamdi, Jouf University.  MATLAB R2018a.

L.ftDoubleArcsine    = @ftDoubleArcsine;
L.ftBackTransform    = @ftBackTransform;
L.dersimonianLaird   = @dersimonianLaird;
L.heterogeneity      = @heterogeneity;
L.predictionInterval = @predictionInterval;
L.eggerTest          = @eggerTest;
L.subgroupTest       = @subgroupTest;
L.hozoSD             = @hozoSD;
L.normcdf_           = @normcdf_;
L.norminv_           = @norminv_;
L.chi2cdf_           = @chi2cdf_;
L.tcdf_              = @tcdf_;
end

% ======================================================================= %
% Proportion transforms
% ======================================================================= %

function [y, v] = ftDoubleArcsine(r, n)
%FTDOUBLEARCSINE  Freeman-Tukey double-arcsine transform.
%
%   [Y,V] = FTDOUBLEARCSINE(R,N) transforms R successes out of N trials onto
%   the variance-stabilised double-arcsine scale
%
%       y = asin(sqrt(r/(n+1))) + asin(sqrt((r+1)/(n+1))),   v = 1/(n+0.5)
%
%   The transform is preferred over the logit for proportion meta-analysis
%   because its variance does not depend on the proportion itself, so studies
%   with proportions near 0 or 1 are not given spuriously large weight
%   (Freeman & Tukey 1950; Barendregt et al. 2013).

r = r(:); n = n(:);
if any(r > n), error('ev_meta_lib:ft', 'r must not exceed n.'); end
y = asin(sqrt(r ./ (n + 1))) + asin(sqrt((r + 1) ./ (n + 1)));
v = 1 ./ (n + 0.5);
end

function p = ftBackTransform(y, n)
%FTBACKTRANSFORM  Back-transform a pooled double-arcsine value to a proportion.
%
%   P = FTBACKTRANSFORM(Y,N) applies the Barendregt-Doi back-transform using
%   the harmonic mean of the study sample sizes, the variant that avoids the
%   bias of the naive inverse at extreme proportions.

nh = numel(n) / sum(1 ./ n(:));                    % harmonic mean sample size
p  = 0.5 * (1 - sign(cos(y)) .* sqrt(1 - ( sin(y) + (sin(y) - 1./sin(y))/nh ).^2));
p  = max(0, min(1, p));
end

% ======================================================================= %
% Random-effects pooling
% ======================================================================= %

function S = dersimonianLaird(y, v, alpha)
%DERSIMONIANLAIRD  Random-effects pooling by the method of moments.
%
%   S = DERSIMONIANLAIRD(Y,V) pools effect estimates Y with within-study
%   variances V and returns a struct with fields:
%
%       est, se, ci, z, p        pooled estimate and inference
%       tau2, Q, df, pQ, I2, H   heterogeneity
%       w, wPct                  random-effects weights
%       fixed                    the fixed-effect counterpart, for contrast

if nargin < 3 || isempty(alpha), alpha = 0.05; end
y = y(:); v = v(:); k = numel(y);

wF   = 1 ./ v;                        % fixed-effect stage, needed for Q
muF  = sum(wF .* y) / sum(wF);
seF  = sqrt(1 / sum(wF));
Q    = sum(wF .* (y - muF).^2);
df   = k - 1;

C    = sum(wF) - sum(wF.^2) / sum(wF);      % between-study variance
tau2 = max(0, (Q - df) / C);

wR   = 1 ./ (v + tau2);               % random-effects stage
mu   = sum(wR .* y) / sum(wR);
se   = sqrt(1 / sum(wR));
zc   = norminv_(1 - alpha/2);

S.est   = mu;      S.se = se;       S.ci = [mu - zc*se, mu + zc*se];
S.z     = mu / se; S.p  = 2 * (1 - normcdf_(abs(S.z)));
S.tau2  = tau2;    S.tau = sqrt(tau2);
S.Q     = Q;       S.df = df;       S.pQ = 1 - chi2cdf_(Q, df);
S.I2    = max(0, 100 * (Q - df) / Q);
S.H     = sqrt(max(1, Q / df));
S.w     = wR;      S.wPct = 100 * wR / sum(wR);
S.k     = k;       S.alpha = alpha;
S.fixed.est = muF; S.fixed.se = seF; S.fixed.ci = [muF - zc*seF, muF + zc*seF];
end

function H = heterogeneity(S)
%HETEROGENEITY  Format the heterogeneity block of a pooled result.
H = sprintf(['Q(%d) = %.2f, p = %.4f; I^2 = %.1f%%; ' ...
             'tau^2 = %.4f; tau = %.4f; H = %.2f'], ...
            S.df, S.Q, S.pQ, S.I2, S.tau2, S.tau, S.H);
end

function pi_ = predictionInterval(S)
%PREDICTIONINTERVAL  Higgins-Thompson-Spiegelhalter 95% prediction interval.
%
%   The interval within which the true effect of a new, exchangeable study is
%   expected to fall.  With substantial tau^2 it is much wider than the
%   confidence interval of the pooled mean, and it is the quantity a
%   practitioner actually needs.

if S.df < 1, pi_ = [NaN NaN]; return; end
tc  = tinv_(1 - S.alpha/2, S.df - 1);
sp  = sqrt(S.tau2 + S.se^2);
pi_ = [S.est - tc*sp, S.est + tc*sp];
end

% ======================================================================= %
% Small-study effects and subgroups
% ======================================================================= %

function E = eggerTest(y, v)
%EGGERTEST  Egger regression test for funnel-plot asymmetry.
%
%   Regresses the standard normal deviate y/se on precision 1/se.  A non-zero
%   intercept indicates small-study effects.  The test has low power below
%   about ten studies, and is not estimable at all when every study SD has
%   been imputed proportionally to its own effect, since y/se is then constant
%   by construction; both cases are flagged in the returned struct.

y = y(:); v = v(:); se = sqrt(v); k = numel(y);
snd  = y ./ se;
prec = 1 ./ se;
if std(prec) / max(eps, mean(prec)) < 1e-8
    E = struct('intercept', NaN, 'se', NaN, 't', NaN, 'p', NaN, ...
               'slope', NaN, 'df', k-2, 'k', k, 'underpowered', true, ...
               'degenerate', true);
    return
end
X = [ones(k,1) prec];
b = X \ snd;
res = snd - X*b;
dfE = k - 2;
if dfE < 1
    E = struct('intercept', b(1), 'se', NaN, 't', NaN, 'p', NaN, ...
               'slope', b(2), 'df', dfE, 'k', k, 'underpowered', true, ...
               'degenerate', false);
    return
end
s2 = (res' * res) / dfE;
if s2 <= 1e-12 * max(eps, var(snd))
    E = struct('intercept', b(1), 'se', NaN, 't', NaN, 'p', NaN, ...
               'slope', b(2), 'df', dfE, 'k', k, 'underpowered', true, ...
               'degenerate', true);
    return
end
Cov = s2 * inv(X' * X);                                             %#ok<MINV>
seB = sqrt(diag(Cov));
E.intercept    = b(1);
E.se           = seB(1);
E.t            = b(1) / seB(1);
E.p            = 2 * (1 - tcdf_(abs(E.t), dfE));
E.slope        = b(2);
E.df           = dfE;
E.k            = k;
E.underpowered = (k < 10);
E.degenerate   = false;
end

function G = subgroupTest(y, v, grp)
%SUBGROUPTEST  Q-between test for differences among subgroups.

lev = unique(grp(:), 'stable');
m   = numel(lev);
est = zeros(m,1); se = zeros(m,1); kk = zeros(m,1);
for i = 1:m
    sel = strcmp(grp(:), lev{i});
    if sum(sel) == 1
        est(i) = y(sel);  se(i) = sqrt(v(sel));  kk(i) = 1;
    else
        Si = dersimonianLaird(y(sel), v(sel));
        est(i) = Si.est;  se(i) = Si.se;  kk(i) = Si.k;
    end
end
wB  = 1 ./ se.^2;
muB = sum(wB .* est) / sum(wB);
Qb  = sum(wB .* (est - muB).^2);
G.levels = lev; G.est = est; G.se = se; G.k = kk;
G.Qb = Qb; G.df = m - 1; G.p = 1 - chi2cdf_(Qb, m - 1);
end

% ======================================================================= %
% Variance imputation
% ======================================================================= %

function sd = hozoSD(lo, hi, n)
%HOZOSD  Estimate a standard deviation from a reported range.
%
%   Applies the range-based estimator of Hozo, Djulbegovic and Hozo (2005):
%   SD ~ range/sqrt(12) for very small N, range/4 for moderate N, range/6 for
%   large N.  Used for primary studies that report a scenario range but no
%   dispersion statistic.

if nargin < 3 || isempty(n), n = 15; end
rng_ = hi - lo;
if n <= 15
    sd = rng_ / sqrt(12);
elseif n <= 70
    sd = rng_ / 4;
else
    sd = rng_ / 6;
end
end

% ======================================================================= %
% Distribution helpers (base MATLAB only, no Statistics Toolbox)
% ======================================================================= %

function p = normcdf_(x),  p = 0.5 * erfc(-x ./ sqrt(2));            end
function x = norminv_(p),  x = -sqrt(2) .* erfcinv(2 * p);           end
function p = chi2cdf_(x,k),p = gammainc(max(0,x) / 2, k / 2, 'lower'); end

function p = tcdf_(x, nu)
%TCDF_  Student t CDF via the regularised incomplete beta function.
xt = nu ./ (nu + x.^2);
ib = betainc(xt, nu/2, 0.5, 'lower');
p  = 1 - 0.5 * ib;
p(x < 0) = 1 - p(x < 0);
end

function x = tinv_(p, nu)
%TINV_  Student t quantile by bisection on TCDF_ (base MATLAB only).
lo = -1e3; hi = 1e3;
for it = 1:200                                                      %#ok<NASGU>
    mid = (lo + hi) / 2;
    if tcdf_(mid, nu) < p, lo = mid; else, hi = mid; end
end
x = (lo + hi) / 2;
end
