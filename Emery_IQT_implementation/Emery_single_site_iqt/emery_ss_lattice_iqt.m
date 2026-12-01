function [RhoV2, Delta, G, F, info] = emery_ss_lattice_iqt(ocont, mu, P, SE, varargin)
% < Description >
%
% [RhoV2, Delta, G, F, info] = emery_ss_lattice_iqt(ocont, mu, P, SE [,options])
%
% IQT version of emery_lattice_asymest.m (same inputs, options and first four
% outputs). Single-site DMFT lattice step of the Emery model, U_p = 0 oxygens,
% asymmetric estimator:
%
%   zeta(w) = w + i*eta + mu - ed - SE(w)
%   W(z,k)  = w (zO - h_pp)^{-1} w^dag,   zO = z - SEeta(w)
%   G(w)    = <1/(zeta - W)>_k             = <R_dd>_k
%   F(w)    = <W/(zeta - W)>_k             = <[(H - E_loc) R]_dd>_k
%   Delta   = F/G,   RhoV2 = max(-Im Delta/pi, 0)
%
% with R = [z - H(k) - diag(SE, SEeta, SEeta)]^{-1} on the explicit (d, px, py)
% model (emery_ss_iqt_model.m). Eliminating the oxygens from R gives exactly the
% expressions above (SEeta on the oxygens only, the Cu part untouched).
% G and F come from ONE adaptive k-mesh per frequency (numerator [1; H - E_loc]).
% <.>_k = (1/4pi^2) int_[-pi,pi]^2 d^2k.
%
% < Option >
% 'eta', ..     : imaginary shift, scalar or one value per frequency (default 1e-4)
% 'SEeta', ..   : causal O broadening on ocont (vector), [] = none (default [])
% 'RelTol', ..  : relative tolerance (default 1e-5)
% 'AbsTol', ..  : absolute tolerance on the k-averaged quantities (default 1e-8)
% 'Threads', .. : IQT worker threads (default 'auto')
%
% < Output >
% RhoV2, Delta, G, F : column vectors on ocont
% info : stats (IQT statistics per frequency), nFailed, nRoundoff, and
%        idErr = max_w |F - (zeta G - 1)| / max_w |F|, the residual of the exact
%        identity F = zeta G - 1 (a direct measure of the integration error)
%
% Requires emery_ss_iqt_model.m and IQT on the path.

eta = 1e-4;  RelTol = 1e-5;  AbsTol = 1e-8;  SEeta = [];  Threads = 'auto';
while ~isempty(varargin)
   switch varargin{1}
      case 'eta',     eta     = varargin{2}; varargin(1:2) = [];
      case 'SEeta',   SEeta   = varargin{2}; varargin(1:2) = [];
      case 'RelTol',  RelTol  = varargin{2}; varargin(1:2) = [];
      case 'AbsTol',  AbsTol  = varargin{2}; varargin(1:2) = [];
      case 'Threads', Threads = varargin{2}; varargin(1:2) = [];
      otherwise, error(['ERR: unknown option ', num2str(varargin{1})]);
   end
end

ocont = ocont(:);  SE = SE(:);  No = numel(ocont);
if numel(SE) ~= No, error('ERR: SE must have numel(ocont) elements.'); end
if isscalar(eta), eta = eta*ones(No,1); else, eta = eta(:); end
if numel(eta) ~= No
   error('ERR: ''eta'' must be a scalar or have numel(ocont) elements.');
end
if isempty(SEeta), SEeta = zeros(No,1); end
SEeta = SEeta(:);
if numel(SEeta) ~= No, error('ERR: ''SEeta'' must have numel(ocont) elements.'); end

[q, eloc] = emery_ss_iqt_model(P);
area = 4*pi^2;                                   % raw IQT integrals -> zone averages

% numerator [1; h]: rows 1-3 give R, rows 4-6 give h*R;  entries R_dd and (hR)_dd
[Hs, ~] = iqt.symbols;
h = Hs - diag(eloc);
cache = iqt.Quad2D([1; h], q, MatrixEntries=[1 1; 4 1], ...
                   AbsTol=AbsTol*area, RelTol=RelTol, Threads=Threads);
cleanup = onCleanup(@() delete(cache));

S = zeros(3,3,No);
S(1,1,:) = SE;  S(2,2,:) = SEeta;  S(3,3,:) = SEeta;
z = ocont + mu + 1i*eta;
[V, stats] = cache.sweep(z.', [-pi pi], [-pi pi], 'SelfEnergy', S);
V = V/area;                                      % rows: G, F

G     = V(1,:).';
F     = V(2,:).';
Delta = F./G;
RhoV2 = max(-imag(Delta)/pi, 0);

% diagnostics
rc = arrayfun(@(s) string(s.Retcode), stats);
info.stats     = stats;
info.nRoundoff = sum(rc == "roundoff");
info.nFailed   = sum(~[stats.Converged] & rc ~= "roundoff");
zeta = z - P.ed - SE;
info.idErr = max(abs(F - (zeta.*G - 1))) / max(abs(F));
if info.nFailed > 0
   warning('emery_ss_lattice_iqt: %d of %d frequencies did not converge (retcodes: %s).', ...
           info.nFailed, No, strjoin(unique(rc(~[stats.Converged] & rc ~= "roundoff")), ', '));
end
end
