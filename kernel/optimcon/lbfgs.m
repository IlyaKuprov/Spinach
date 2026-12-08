% Calculates an approximation to the Newton-Raphson search
% direction for maximising a function using past gradients
% to build a serviceable substitute to a Hessian. The Hes-
% sian matrix is not formed explicitly. Syntax:
%
%            direction=lbfgs(dx_hist,dg_hist,g)
%
% Parameters:
%
%    dx_hist         - history of x increments, a stack 
%                      of column vectors, from the latest
%                      to the earliest
%
%    dg_hist         - history of gradient increments,
%                      a stack of column vectors, from 
%                      the latest to the earliest
%
%    g               - current gradient
%
% Outputs:
%
%    direction       - LBFGS approximation to the 
%                      maximisation step vector
%
% david.goodwin@inano.au.dk
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=lbfgs.m>

function direction=lbfgs(dx_hist,dg_hist,g)

% Check consistency
grumble(dx_hist,dg_hist,g);

% Curv. tolerance
curv_rel_tol=0.01;  

% Relevant inner products
dgdx=sum(dg_hist.*dx_hist,1); 
dgdg=sum(dg_hist.*dg_hist,1);
dxdx=sum(dx_hist.*dx_hist,1); 

% Curvature pair validation
valid=isfinite(dgdx)&isfinite(dgdg)&isfinite(dxdx)&...
      (dgdg>0)&(dxdx>0)&(dgdx<-curv_rel_tol*sqrt(dgdg.*dxdx));

% Dropping bad pairs
dx_hist=dx_hist(:,valid);
dg_hist=dg_hist(:,valid);

% Return steepest ascent if all pairs are bad
if isempty(dx_hist)
    direction=g; return; 
end

% Initialise variables
N=size(dx_hist,2);
alpha=zeros(1,N);
p=zeros(1,N);

% History
for n=1:N
    p(n)=1/(dg_hist(:,n)'*dx_hist(:,n));
    alpha(n)=p(n)*dx_hist(:,n)'*g;
    g=g-alpha(n)*dg_hist(:,n);
end

% Scaling of initial inverse Hessian (identity matrix)
p_k=dg_hist(:,1)'*dx_hist(:,1)/sum(dg_hist(:,1).^2);

% Direction
direction=p_k*g;
for n=N:-1:1
    b=p(n)*dg_hist(:,n)'*direction;
    direction=direction+dx_hist(:,n)*(alpha(n)-b);
end

% Convert to ascent
direction=-direction;

end

% Consistency enforcement
function grumble(dx_hist,dg_hist,g_new)
if (size(dx_hist,2)~=size(dg_hist,2))||(size(g_new,2)~=1)
    error('all vector inputs must be column vector arrays.');
end
if (~isempty(dx_hist))&&((size(dx_hist,1)~=size(g_new,1))||...
                         (size(dg_hist,1)~=size(g_new,1)))
    error('dx_hist and dg_hist must have the same number of rows as g_new.');
end
if (~isreal(dx_hist))||(~isreal(dg_hist))||(~isreal(g_new))
    error('all vector inputs must be real.');
end
if any(~isfinite(dx_hist(:)))||any(~isfinite(dg_hist(:)))||...
   any(~isfinite(g_new(:)))
    error('all vector inputs must be finite.');
end
end

% If someone steals your password, you can change it. But if someone
% steals your thumbprint, you can't get a new thumb. The failure mod-
% es are very different.
%
% Bruce Schneier, on biometric security

