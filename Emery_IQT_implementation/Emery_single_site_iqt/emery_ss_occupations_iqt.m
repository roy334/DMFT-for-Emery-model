function [nd, np, ntot, Ad, Ap, info] = emery_ss_occupations_iqt(ocont, mu, P, SE, T, varargin)
% < Description >
%
% [nd, np, ntot, Ad, Ap, info] = emery_ss_occupations_iqt(ocont, mu, P, SE, T [,options])
%
% IQT version of emery_occupations.m (same inputs, options and outputs).
% Occupations of the Emery model in single-site DMFT from the local Cu
% self-energy SE(w), on the real axis (no continuation of Sigma):
%
%   R(k,w) = [z - H(k) - diag(SE, SEeta, SEeta)]^{-1},   z = w + i*eta + mu
%   A_d = -Im <R_dd>_k / pi
%   A_p = -Im <R_pxpx + R_pypy>_k / (2 pi)      (per O orbital)
%   nd = 2 int dw f(w) A_d,   np = 2 int dw f(w) A_p,   ntot = nd + 2 np
%
% Identical to emery_occupations.m: eliminating the oxygens from R gives
% G_dd = 1/(z - ed - W - SE) and tr G_pp = tr (zO-h_pp)^{-1} + G_dd w (zO-h_pp)^{-2} w^dag.
%
% < Option >
% 'eta', ..     : broadening (default 0.02), scalar or one value per frequency.
%                 IQT itself works at small eta; the finite eta here only sets
%                 the width of the bare O features for the trapz over ocont.
% 'SEeta', ..   : O broadening on ocont (vector). Default [] = removed (physical
%                 U_p = 0 oxygens); pass the loop's SEeta(ocont) to reproduce the loop.
% 'RelTol', ..  : relative tolerance (default 1e-5)
% 'Threads', .. : IQT worker threads (default 'auto')
%
% Requires emery_ss_iqt_model.m and IQT on the path.

eta = 0.02;  RelTol = 1e-5;  SEeta = [];  Threads = 'auto';
while ~isempty(varargin)
   switch varargin{1}
      case 'eta',     eta     = varargin{2}; varargin(1:2) = [];
      case 'RelTol',  RelTol  = varargin{2}; varargin(1:2) = [];
      case 'SEeta',   SEeta   = varargin{2}; varargin(1:2) = [];
      case 'Threads', Threads = varargin{2}; varargin(1:2) = [];
      otherwise, error(['ERR: unknown option ', num2str(varargin{1})]);
   end
end

ocont = ocont(:);  SE = SE(:);  No = numel(ocont);
if isscalar(eta), eta = eta*ones(No,1); else, eta = eta(:); end
if numel(eta) ~= No
   error('ERR: ''eta'' must be a scalar or have numel(ocont) elements.');
end
if isempty(SEeta), SEeta = zeros(No,1); end
SEeta = SEeta(:);
if numel(SEeta) ~= No, error('ERR: ''SEeta'' must have numel(ocont) elements.'); end

[q, ~] = emery_ss_iqt_model(P);
area = 4*pi^2;

cache = iqt.Quad2D(iqt.constant(1,2), q, MatrixEntries=[1 1; 2 2; 3 3], ...
                   AbsTol=1e-8*area, RelTol=RelTol, Threads=Threads);
cleanup = onCleanup(@() delete(cache));

S = zeros(3,3,No);
S(1,1,:) = SE;  S(2,2,:) = SEeta;  S(3,3,:) = SEeta;
z = ocont + mu + 1i*eta;
[V, stats] = cache.sweep(z.', [-pi pi], [-pi pi], 'SelfEnergy', S);
V = V/area;                                      % rows: G_dd, G_pxpx, G_pypy

Ad = -imag(V(1,:)).'/pi;
Ap = -imag(V(2,:) + V(3,:)).'/(2*pi);
fw = 1./(exp(ocont/T)+1);
nd = 2*trapz(ocont, fw.*Ad);
np = 2*trapz(ocont, fw.*Ap);
ntot = nd + 2*np;

rc = arrayfun(@(s) string(s.Retcode), stats);
info.stats   = stats;
info.nFailed = sum(~[stats.Converged] & rc ~= "roundoff");
if info.nFailed > 0
   warning('emery_ss_occupations_iqt: %d of %d frequencies did not converge.', info.nFailed, No);
end
end
