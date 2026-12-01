%% Orbital-resolved spectral functions and self-energies of a converged Emery plaquette CDMFT run
%
% Spectra (emery_cdmftK_spectra.m, physical oxygens, Sigma_eta removed):
%   Cu:  A_K(w) = -Im <G_KK>/pi per cluster momentum; local Cu DOS A_d = mean_K A_K
%        (= (1/4) Tr G_site, the trace is basis independent)
%   O :  A_p(w) = -Im Tr G_OO/(8 pi), averaged over all 8 O of the supercell, from
%        G_OO(k) = A(k) + A w^dag G_dd(k) w A with the PHYSICAL Cu Green's function at
%        k = k~ + Q, G_dd(k) = u_Q^dag G_K(k~) u_Q
%   total per spin and unit cell: A_d + 2 A_p
% Self-energies: Sigma_K. Low-frequency scaling of -Im Sigma_K:
%   -Im Sigma_K(w) - (-Im Sigma_K(0)) ~ b |w|^alpha, fitted separately for w > 0 and w < 0
%   in the window wfit = [wlo, whi]; Fermi liquid: alpha = 2, and at finite T
%   -Im Sigma_K(w) ~ c (w^2 + (pi T)^2) with c = -Im Sigma_K(0)/(pi T)^2.
% Every panel is a separate figure, saved as a separate pdf next to the run file.

clear
fileRun = 'CDMFT_Emery_K_U11.1_mu10_T0.05_1_SEeta2pole';                          % <- full path of the converged CDMFT_Emery_K_...mat file


S = load(fileRun, 'ocont', 'SE', 'mu', 'P', 'T', 'U', 'nd');
ocont = S.ocont(:);  SE = S.SE;
if size(SE,1) ~= numel(ocont), SE = SE.'; end            % Noc x 4
[fp, fn] = fileparts(fileRun);
savefig_pdf = @(tag) exportgraphics(gcf, fullfile(fp, [fn, '_', tag, '.pdf']), 'ContentType', 'vector');

% font sizes (ticks, axis labels, title, legend)
fsTick = 16;  fsLabel = 18;  fsTitle = 18;  fsLeg = 14;

% linear grid for the spectra (Sigma_K interpolated), physical oxygens: no Sigma_eta
eta = 0.02;
wf  = linspace(-25, 15, 4001).';
SEf = interp1(ocont, real(SE), wf) + 1i*interp1(ocont, imag(SE), wf);
[nd, np, ntot, AK, Ap] = emery_cdmftK_spectra(wf, S.mu, S.P, SEf, S.T, ...
         'Method','adaptive', 'RelTol',1e-3, 'eta',eta, 'SEeta',[], '-v');
Ad = mean(AK, 2);                                         % local Cu DOS per spin
fprintf('n_d = %.4f (impurity %.4f), n_p = %.4f per O, n_tot = %.4f\n', nd, S.nd(end), np, ntot);
fprintf('sum rules: Cu %.4f, O %.4f\n', trapz(wf,Ad), trapz(wf,Ap));

ttl  = sprintf('U = %g, \\mu = %g, T = %g, n_{tot} = %.3f', S.U, S.mu, S.T, ntot);
Klab = {'(0,0)', '(\pi,0) = (0,\pi)', '(\pi,\pi)'};  iK = [1 2 4];

%% 1. orbital-resolved DOS
figure; hold on; box on;
plot(wf, Ad, 'LineWidth', 1.5);
plot(wf, Ap, 'LineWidth', 1.5);
plot(wf, Ad + 2*Ap, 'k', 'LineWidth', 1.0);
xline(0, '--', 'Color', [0.5 0.5 0.5]);
xlim([-20 10]); xlabel('\omega'); ylabel('A(\omega) per spin');
legend({'Cu d_{x^2-y^2}', 'O p (avg. over all O)', 'total'}, 'Location', 'best');
title(ttl); hold off
setFonts(gca, fsTick, fsLabel, fsTitle, fsLeg);
savefig_pdf('DOS');

%% 2. Cu spectral function per cluster momentum
figure; hold on; box on;
for j = 1:3, plot(wf, AK(:,iK(j)), 'LineWidth', 1.5); end
xline(0, '--', 'Color', [0.5 0.5 0.5]);
xlim([-20 10]); xlabel('\omega'); ylabel('A_K(\omega)');
legend(Klab, 'Location', 'best'); title(['Cu, cluster momenta: ', ttl]); hold off
setFonts(gca, fsTick, fsLabel, fsTitle, fsLeg);
savefig_pdf('AK');

%% 3. zoom around E_F
figure; hold on; box on;
plot(wf, Ad, wf, Ap, 'LineWidth', 1.5);
for j = 1:3, plot(wf, AK(:,iK(j)), '--', 'LineWidth', 1.0); end
xline(0, '--', 'Color', [0.5 0.5 0.5]);
xlim([-3 3]); xlabel('\omega'); ylabel('A(\omega)');
legend([{'Cu d', 'O p'}, Klab], 'Location', 'best'); title(['near E_F: ', ttl]); hold off
setFonts(gca, fsTick, fsLabel, fsTitle, fsLeg);
savefig_pdf('nearEF');

%% 4. -Im Sigma_K
figure; hold on; box on;
for j = 1:3, plot(ocont, -imag(SE(:,iK(j))), 'LineWidth', 1.5); end
xlim([-20 10]); xlabel('\omega'); ylabel('-Im \Sigma_K(\omega)');
legend(Klab, 'Location', 'best'); title(['-Im \Sigma_K: ', ttl]); hold off
setFonts(gca, fsTick, fsLabel, fsTitle, fsLeg);
savefig_pdf('ImSigmaK');

%% 5. Re Sigma_K
figure; hold on; box on;
for j = 1:3, plot(ocont, real(SE(:,iK(j))), 'LineWidth', 1.5); end
yline(S.U*nd/2, ':', 'U n_d/2');
xlim([-20 10]); xlabel('\omega'); ylabel('Re \Sigma_K(\omega)');
legend(Klab, 'Location', 'best'); title(['Re \Sigma_K: ', ttl]); hold off
setFonts(gca, fsTick, fsLabel, fsTitle, fsLeg);
savefig_pdf('ReSigmaK');

%% 6. -Im Sigma_K at low frequency (linear axes), with the Fermi-liquid form
[~, i0] = min(abs(ocont));
ImS0 = -imag(SE(i0,:));                                  % -Im Sigma_K(w ~ 0)
wz   = 1;                                                % zoom window |w| <= wz
figure; hold on; box on;
co = get(gca, 'ColorOrder');
for j = 1:3
   c = ImS0(iK(j))/(pi*S.T)^2;
   plot(ocont, -imag(SE(:,iK(j))), 'Color', co(j,:), 'LineWidth', 1.5);
   plot(ocont, c*(ocont.^2 + (pi*S.T)^2), ':', 'Color', co(j,:), 'LineWidth', 1.0);
end
xline(0, '--', 'Color', [0.5 0.5 0.5]);
xlim([-wz wz]); ylim([0, 1.2*max(max(-imag(SE(abs(ocont)<=wz, iK))))]);
xlabel('\omega'); ylabel('-Im \Sigma_K(\omega)');
legend({Klab{1}, 'c(\omega^2+(\piT)^2)', Klab{2}, '', Klab{3}, ''}, 'Location', 'best');
title(['-Im \Sigma_K at low \omega: ', ttl]); hold off
setFonts(gca, fsTick, fsLabel, fsTitle, fsLeg);
savefig_pdf('ImSigmaK_lowfreq');

%% 7. power law: -Im Sigma_K(w) - (-Im Sigma_K(0)) vs |w| (log-log), and fitted exponents
wfit = [3*S.T, 0.6];                                     % fit window in |w| (above T)
figure; hold on; box on;
sides = [1 -1];  mk = {'-', '--'};
fprintf('\nLow-frequency fit  -Im Sigma_K(w) - (-Im Sigma_K(0)) = b |w|^alpha,  %.3g < |w| < %.3g\n', wfit);
fprintf('%-20s %8s %8s %8s %8s %12s\n', 'K', 'alpha+', 'b+', 'alpha-', 'b-', '-ImSigma(0)');
alpha = zeros(3,2);  bfit = alpha;
for j = 1:3
   for s = 1:2
      m  = sides(s)*ocont > 0 & abs(ocont) <= 2;
      x  = abs(ocont(m));  y = -imag(SE(m,iK(j))) - ImS0(iK(j));
      loglog(x, max(y, 1e-6), mk{s}, 'Color', co(j,:), 'LineWidth', 1.3);
      mf = x >= wfit(1) & x <= wfit(2) & y > 0;
      p  = polyfit(log(x(mf)), log(y(mf)), 1);
      alpha(j,s) = p(1);  bfit(j,s) = exp(p(2));
   end
   fprintf('%-20s %8.2f %8.3f %8.2f %8.3f %12.4f\n', Klab{j}, alpha(j,1), bfit(j,1), alpha(j,2), bfit(j,2), ImS0(iK(j)));
end
xr = logspace(log10(S.T/5), log10(2), 50);
loglog(xr, 0.5*xr.^2, 'k:', 'LineWidth', 1.0);
loglog(xr, 0.5*xr, 'k-.', 'LineWidth', 1.0);
xline(S.T, ':', 'T');  xline(wfit(1), ':');  xline(wfit(2), ':');
set(gca, 'XScale', 'log', 'YScale', 'log');
xlim([S.T/5 2]); ylim([1e-4 2]);
xlabel('|\omega|'); ylabel('-Im \Sigma_K(\omega) + Im \Sigma_K(0)');
legend({[Klab{1} ', \omega>0'], [Klab{1} ', \omega<0'], [Klab{2} ', \omega>0'], [Klab{2} ', \omega<0'], ...
        [Klab{3} ', \omega>0'], [Klab{3} ', \omega<0'], '\propto \omega^2', '\propto |\omega|'}, ...
       'Location', 'southeast');
title(['low-\omega scaling: ', ttl]); hold off
setFonts(gca, fsTick, fsLabel, fsTitle, fsLeg);
savefig_pdf('ImSigmaK_scaling');

%% 8. local exponent d ln(-Im Sigma_K + Im Sigma_K(0)) / d ln|w|
figure; hold on; box on;
for j = 1:3
   for s = 1:2
      m  = sides(s)*ocont > 0 & abs(ocont) <= 2;
      x  = abs(ocont(m));  y = -imag(SE(m,iK(j))) - ImS0(iK(j));
      [x, o] = sort(x);  y = y(o);  ok = y > 0;
      plot(x(ok), gradient(log(y(ok)), log(x(ok))), mk{s}, 'Color', co(j,:), 'LineWidth', 1.3);
   end
end
yline(2, 'k:', '\alpha = 2 (FL)');  yline(1, 'k-.', '\alpha = 1 (MFL)');  xline(S.T, ':', 'T');
set(gca, 'XScale', 'log');  xlim([S.T/5 2]);  ylim([0 4]);
xlabel('|\omega|'); ylabel('d ln(-Im\Sigma_K + Im\Sigma_K(0)) / d ln|\omega|');
legend({[Klab{1} ', \omega>0'], [Klab{1} ', \omega<0'], [Klab{2} ', \omega>0'], [Klab{2} ', \omega<0'], ...
        [Klab{3} ', \omega>0'], [Klab{3} ', \omega<0']}, 'Location', 'best');
title(['local exponent: ', ttl]); hold off
setFonts(gca, fsTick, fsLabel, fsTitle, fsLeg);
savefig_pdf('ImSigmaK_exponent');

%% ------------------------------------------------------------------------
function setFonts(ax, fsTick, fsLabel, fsTitle, fsLeg)
% font sizes of tick labels, axis labels, title and legend of the axes ax
ax.FontSize = fsTick;
ax.XLabel.FontSize = fsLabel;
ax.YLabel.FontSize = fsLabel;
ax.Title.FontSize  = fsTitle;
lg = ax.Legend;
if ~isempty(lg), lg.FontSize = fsLeg; end
end
