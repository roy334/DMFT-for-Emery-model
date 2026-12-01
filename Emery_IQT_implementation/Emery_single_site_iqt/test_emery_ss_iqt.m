% Quick check of the IQT single-site lattice step against the integral2 version
% (needs emery_lattice_asymest.m, emery_occupations.m and emeryW.m on the path).
P = struct('ed',0,'ep',8,'tpd',1.5,'tpp',1,'tpp2',1);
mu = 11.2;  T = 1/25;  U = 11.1;
etamx = 0.3;  wc = 5;  wb = 20;
SEeta = @(w) etamx*wb*w(:)./((w(:)+1i*wc).*(w(:)+1i*wb));
w  = linspace(-15,10,41).';
SE = U/2 - 0.5i + 0*w;                      % simple causal test self-energy

[R1,D1,G1,F1]       = emery_lattice_asymest(w,mu,P,SE,'eta',1e-2,'SEeta',SEeta(w),'RelTol',1e-6,'AbsTol',1e-9);
[R2,D2,G2,F2,info]  = emery_ss_lattice_iqt (w,mu,P,SE,'eta',1e-2,'SEeta',SEeta(w));
fprintf('lattice: max|dG|/max|G| = %.2e, max|dDelta|/max|Delta| = %.2e, idErr = %.2e\n', ...
        max(abs(G1-G2))/max(abs(G1)), max(abs(D1-D2))/max(abs(D1)), info.idErr);

wf = linspace(-25,25,2001).';  SEf = U/2 - 0.5i + 0*wf;
[nd1,np1,nt1] = emery_occupations       (wf,mu,P,SEf,T,'eta',0.05);
[nd2,np2,nt2] = emery_ss_occupations_iqt(wf,mu,P,SEf,T,'eta',0.05);
fprintf('occupations: nd %.5f vs %.5f, np %.5f vs %.5f, ntot %.5f vs %.5f\n', nd1,nd2,np1,np2,nt1,nt2);
