%% Benchmark: single-site Emery DMFT, IQT vs integral2 implementation
% Compares two converged runs with identical NRG settings:
%   DOS, A_d, A_p (on a linear grid), -Im Sigma_d, Gamma_d, occupations, timing.
% Spectra/occupations of each run are computed with ITS OWN lattice code
% (integral2 run -> emery_occupations.m, IQT run -> emery_ss_occupations_iqt.m),
% so the comparison tests both the converged solutions and the post-processing.
% Needs on the path: IQT, this folder, and Emery_integrate2_implementation/Emery_single_site
% (for emery_occupations.m and emeryW.m).

base = [go('mu'),'/DMFT/Emery_code/'];
f = {[base,'Emery_integrate2_implementation/Emery_single_site/', ...
      'Ex_single_site_Emery_U_12_mu_10_T_0.05_ep_2.8_tpd_2_tpp2_0.2_hubbardI_0_SEeta2pole.mat'], ...
     [base,'Emery_IQT_implementation/Emery_single_site_iqt/', ...
      'Ex_single_site_Emery_U_12_mu_10_T_0.05_ep_2.8_tpd_2_tpp2_0.2_hubbardI_0_SEeta2pole_Lambda_2_nz_2_IQT.mat']};
lab = {'integral2', 'IQT'};

eta = 0.02;  W = 25;                                 % same as Step 5 of the DMFT scripts
wf  = linspace(-W, W, 8*W/eta + 1).';

S = cell(1,2);  Ad = zeros(numel(wf),2);  Ap = Ad;
nd_l = zeros(1,2);  np_l = nd_l;  nt_l = nd_l;  nd_imp = nd_l;  tpp = nd_l;  tocc = nd_l;
for s = 1:2
   S{s} = load(f{s}, 'ocont','SE','Rhoin','mu','P','T','nd','tIter','Lambda','nz','Nkeep');
   SEf  = interp1(S{s}.ocont, S{s}.SE, wf, 'linear');
   tic;
   if s == 1
      [nd_l(s), np_l(s), nt_l(s), Ad(:,s), Ap(:,s)] = emery_occupations(wf, S{s}.mu, S{s}.P, SEf, S{s}.T, 'eta', eta);
   else
      [nd_l(s), np_l(s), nt_l(s), Ad(:,s), Ap(:,s)] = emery_ss_occupations_iqt(wf, S{s}.mu, S{s}.P, SEf, S{s}.T, 'eta', eta);
   end
   tocc(s)   = toc;
   nd_imp(s) = S{s}.nd(end);
   tpp(s)    = mean(S{s}.tIter);
end
Atot = Ad + 2*Ap;

% ---------- settings check ----------
fprintf('Settings: Lambda %g/%g, nz %g/%g, Nkeep %g/%g\n', ...
        S{1}.Lambda, S{2}.Lambda, S{1}.nz, S{2}.nz, S{1}.Nkeep, S{2}.Nkeep);

% ---------- occupations ----------
fprintf('\n%-10s %9s %9s %9s %9s %9s %9s\n','','nd(imp)','nd(latt)','np','ntot','int Ad','int Ap');
for s = 1:2
   fprintf('%-10s %9.5f %9.5f %9.5f %9.5f %9.5f %9.5f\n', lab{s}, nd_imp(s), nd_l(s), np_l(s), nt_l(s), ...
           trapz(wf,Ad(:,s)), trapz(wf,Ap(:,s)));
end
fprintf('%-10s %9.1e %9.1e %9.1e %9.1e\n','|diff|', abs(diff(nd_imp)), abs(diff(nd_l)), abs(diff(np_l)), abs(diff(nt_l)));

% ---------- spectra and self-energy ----------
w   = S{1}.ocont(:);
SE1 = S{1}.SE(:);  SE2 = S{2}.SE(:);
G1  = S{1}.Rhoin(:,end);  G2 = S{2}.Rhoin(:,end);
far = abs(w) > 0.05 & abs(w) < 20;                   % exclude the Sigma pole region at w ~ 0
fprintf('\nmax|dA|/max|A|:  A_d %.1e,  A_p %.1e,  DOS %.1e\n', ...
        max(abs(diff(Ad,1,2)))/max(Ad(:,1)), max(abs(diff(Ap,1,2)))/max(Ap(:,1)), max(abs(diff(Atot,1,2)))/max(Atot(:,1)));
fprintf('Gamma_in (last): max|dGamma|/max Gamma = %.1e\n', max(abs(G1-G2))/max(G1));
fprintf('Sigma_d, 0.05 < |w| < 20: max |dSigma|/|Sigma| = %.1e\n', max(abs(SE1(far)-SE2(far))./abs(SE1(far))));

% ---------- timing ----------
fprintf('\nmean time per DMFT iteration: %.1f s (integral2) vs %.1f s (IQT)\n', tpp);
fprintf('spectra + occupations on %d points: %.1f s (integral2) vs %.1f s (IQT)\n', numel(wf), tocc);

% ---------- plots: one figure per quantity ----------
fsTick = 20; fsLabel = 22; fsLeg = 18;   % font sizes: ticks, axis labels, legend
lw = 2.5;  axw = 2;                      % plot line width, axes border width
ls = {'-','--'};
fmt = @(ax) set(ax, 'FontSize', fsTick, 'LineWidth', axw, 'TickLength', [0.015 0.015]);
plots = {wf, Atot, 'DOS (A_d + 2A_p)'; wf, Ad, 'A_d(\omega)'; wf, Ap, 'A_p(\omega)'};
for p = 1:3
   figure; hold on; box on;
   for s = 1:2, plot(plots{p,1}, plots{p,2}(:,s), ls{s}, 'LineWidth', lw); end
   xline(0, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5, 'HandleVisibility', 'off');
   xlim([-20 10]); xlabel('\omega [t_{pp}]'); ylabel(plots{p,3});
   fmt(gca); lg = legend(lab, 'Location', 'best', 'FontSize', fsLeg);
   set(get(gca,'XLabel'),'FontSize',fsLabel); set(get(gca,'YLabel'),'FontSize',fsLabel); hold off;
end

figure; hold on; box on;
plot(w, -imag(SE1), ls{1}, w, -imag(SE2), ls{2}, 'LineWidth', lw);
xlim([-20 10]); xlabel('\omega [t_{pp}]'); ylabel('-Im \Sigma_d(\omega)');
fmt(gca); set(gca, 'YScale', 'log'); legend(lab, 'Location', 'best', 'FontSize', fsLeg);
set(get(gca,'XLabel'),'FontSize',fsLabel); set(get(gca,'YLabel'),'FontSize',fsLabel); hold off;

figure; hold on; box on;
plot(w, G1, ls{1}, w, G2, ls{2}, 'LineWidth', lw);
xlim([-20 10]); xlabel('\omega [t_{pp}]'); ylabel('\Gamma_d(\omega)');
fmt(gca); legend(lab, 'Location', 'best', 'FontSize', fsLeg);
set(get(gca,'XLabel'),'FontSize',fsLabel); set(get(gca,'YLabel'),'FontSize',fsLabel); hold off;

figure; box on;
semilogy(w(far), abs(SE1(far)-SE2(far))./abs(SE1(far)), '.', 'MarkerSize', 12);
xlabel('\omega [t_{pp}]'); ylabel('|\Delta\Sigma_d| / |\Sigma_d|'); title('relative difference IQT vs integral2');
fmt(gca); set(get(gca,'XLabel'),'FontSize',fsLabel); set(get(gca,'YLabel'),'FontSize',fsLabel);
set(get(gca,'Title'),'FontSize',fsLabel);


%% Comparing runtime of asymmetric estimators

S  = load(f{2},'ocont','SE','mu','P');
etamx = 0.3; wc = 5; wb = 20;
SEeta = @(w) etamx*wb*w(:)./((w(:)+1i*wc).*(w(:)+1i*wb));
tic; emery_lattice_asymest(S.ocont,S.mu,S.P,S.SE,'eta',1e-4,'SEeta',SEeta(S.ocont)); t1 = toc;
tic; emery_ss_lattice_iqt (S.ocont,S.mu,S.P,S.SE,'eta',1e-4,'SEeta',SEeta(S.ocont)); t2 = toc;
fprintf('lattice step: %.2f s (integral2, RelTol 1e-3) vs %.2f s (IQT, RelTol 1e-5)\n', t1, t2);