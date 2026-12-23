function [s2j,sigma2j_post,Tjv,Svv,Lvj,sigma2j,sigma2j_post0,Lvjsigma2j,scaleJ,scaleLvj,converged,iters,rel_change] = sSSBLpp_ultralarge(Svv,Lvj,parcellation,param)
if nargin < 4 || isempty(param)
    param = struct();
end
if isfield(param,'run_bash_mode') && ~isempty(param.run_bash_mode)
    run_bash_mode = param.run_bash_mode;
else
    run_bash_mode = false;
end
% Elastic Net_Sparse Bayesian Learning
%% Static parameters
[p,q]         = size(Lvj);
Ip            = spdiags(ones(p,1),0,p,p);
a             = length(parcellation);
maxiter_outer = 60;
if isfield(param,'maxiter_outer') && ~isempty(param.maxiter_outer)
    maxiter_outer = param.maxiter_outer;
end
tol           = 0;
if isfield(param,'tol') && ~isempty(param.tol)
    tol           = param.tol;
end
maxiter_inner = 1;
s_alpha       = q;
r_alpha       = q;
s_rho         = 1;
r_rho         = 1;

%% Declaring dinamic variables
sigma2j_post  = zeros(q,1);
s2j           = zeros(q,1);
etha          = zeros(q,1);

%% Initial values
sigma2j       = 1E0*ones(q,1);
sigma2x       = 1E0;
alpha         = 1E0;
rho           = 1E0;

%% Scaling Lead Field
Ljv           = Lvj';
scaleLvj      = sqrt(real(trace(Lvj*Ljv))/p);
if ~isfinite(scaleLvj) || scaleLvj <= 0
    error('sSSBLpp_ultralarge:InvalidLeadFieldScale', 'Lead field scale must be finite and positive.');
end
Lvj           = Lvj/scaleLvj;
Ljv           = Ljv/scaleLvj;

%% Pre-normalize sensor covariance for amplitude/unit scale invariance
Svv           = 0.5*(Svv + Svv');
scaleSvv      = real(trace(Svv))/p;
if ~isfinite(scaleSvv) || scaleSvv <= 0
    error('sSSBLpp_ultralarge:InvalidCovarianceTrace', 'Input covariance Svv must have a finite positive real trace.');
end
Svv           = Svv/scaleSvv;

%% Scaling data using a first pass solution
sigma2jLjv    = spdiags(2*sigma2j,0,q,q)*Ljv;
sigma2j_post0 = sigma2jLjv/(Lvj*sigma2jLjv+sigma2x*Ip);
Lvjsigma2j    = sigma2jLjv';
% Compute diagonals of the posterior covariance
for count_gen = 1:q
    sigma2j_post(count_gen) = real(2*sigma2j(count_gen) - sigma2j_post0(count_gen,:)*Lvjsigma2j(:,count_gen));
end
sigma2j_post  = max(sigma2j_post, 0);
% Iterative Transfer Operator
Tjv           = (1/sigma2x).*(sigma2jLjv-sigma2j_post0*(Lvjsigma2j*Ljv));
% Compute empirical covariance
SvvTvj        = Svv*Tjv';
for count_gen = 1:q
    s2j(count_gen) = abs(Tjv(count_gen,:)*SvvTvj(:,count_gen));
end
% scaleJ        = mean(abs(s2j + sigma2j_post))/mean(abs(sigma2j_post));
scaleJ        = mean(abs(s2j))/mean(abs(sigma2j_post));
if ~isfinite(scaleJ) || scaleJ <= 0
    scaleJ    = 1;
end
Svv           = Svv/scaleJ;
scaleJ        = scaleSvv*scaleJ;

%% Outer cycle
if ~run_bash_mode
    process_waitbar = waitbar(0,'Please wait...');
end
converged     = false;
iters         = 0;
rel_change    = NaN;
for cont1 = 1:maxiter_outer
    sigma2j_prev = sigma2j;
    if ~run_bash_mode
        waitbar((cont1)/(maxiter_outer),process_waitbar,strcat('sSSBLpp loop # ',num2str(cont1)));
        disp(['sSSBLpp loop # ',num2str(cont1)])
    end
    %% Inner cycle
    for cont11 = 1:maxiter_inner
        sigma2jLjv                  = spdiags(2*sigma2j,0,q,q)*Ljv;
        sigma2j_post0               = sigma2jLjv/(Lvj*sigma2jLjv+sigma2x*Ip);
        Lvjsigma2j                  = sigma2jLjv';
        % Compute diagonals of the posterior covariance
        for count_gen = 1:q
            sigma2j_post(count_gen) = real(2*sigma2j(count_gen)-sigma2j_post0(count_gen,:)*Lvjsigma2j(:,count_gen));
        end
        sigma2j_post                = max(sigma2j_post, 0);
        % Iterative Transfer Operator
        Tjv                         = (1/sigma2x).*(sigma2jLjv-sigma2j_post0*(Lvjsigma2j*Ljv));
        % Compute empirical covariance
        SvvTvj                      = Svv*Tjv';
        for count_gen = 1:q
            s2j(count_gen)          = abs(Tjv(count_gen,:)*SvvTvj(:,count_gen));
        end
        % Update Gammas
        for area = 1:a
            idx_area                = parcellation{area};
            group_sum               = sum(max(real(s2j(idx_area) + sigma2j_post(idx_area)), 0));
            etha(idx_area)          = sqrt((1./4).^2+(alpha*rho).*group_sum)-1./4;
        end
        gamma                       = rho + etha;
        sigma2j_bar                 = etha./gamma;
        sigma2j                     = (1/(2*alpha))*sigma2j_bar;
    end
    %% Update alpha
    idx_alpha  = find(sigma2j_bar > 0);
    alpha      = (length(idx_alpha)/2 + s_alpha)/(sum(max(real(s2j(idx_alpha) + sigma2j_post(idx_alpha)), 0)./(sigma2j_bar(idx_alpha))) + r_alpha);
    %% Update rho
    denom_bar  = max(1 - sigma2j_bar, 1e-12);
    f_aux      = @(k_aux) r_rho + sum(ones(q,1)./denom_bar)/q - (s_rho - 1/2)/k_aux - trascendent_term(k_aux);
    rho_lo     = 1e-6;
    rho_hi     = 70000;
    f_lo       = f_aux(rho_lo);
    f_hi       = f_aux(rho_hi);
    if isfinite(f_lo) && isfinite(f_hi) && (f_lo * f_hi <= 0)
        rho    = fzero(f_aux,[rho_lo rho_hi]);
    elseif isfinite(f_lo) && isfinite(f_hi) && (f_lo > 0) && (f_hi > 0)
        rho_lo_ext = 1e-12;
        f_lo_ext   = f_aux(rho_lo_ext);
        if isfinite(f_lo_ext) && (f_lo_ext <= 0)
            rho = fzero(f_aux,[rho_lo_ext rho_lo]);
        else
            rho = rho_lo_ext;
        end
    elseif isfinite(f_lo) && isfinite(f_hi) && (f_lo < 0) && (f_hi < 0)
        rho_hi_ext = 1e8;
        f_hi_ext   = f_aux(rho_hi_ext);
        if isfinite(f_hi_ext) && (f_hi_ext >= 0)
            rho = fzero(f_aux,[rho_hi rho_hi_ext]);
        else
            rho = rho_hi;
        end
    else
        rho    = rho_hi;
    end
    sigma2j    = (1/(2*alpha))*sigma2j_bar;

    rel_change = norm(sigma2j - sigma2j_prev)/max(norm(sigma2j_prev), eps);
    iters      = cont1;
    if tol > 0 && cont1 > 1 && isfinite(rel_change) && (rel_change < tol)
        converged = true;
        break;
    end
end
if ~converged
    if tol > 0
        converged = isfinite(rel_change) && (rel_change < tol);
    else
        converged = isfinite(rel_change) && (rel_change < 1e-6);
    end
end
if ~run_bash_mode
    delete(process_waitbar);
end
end