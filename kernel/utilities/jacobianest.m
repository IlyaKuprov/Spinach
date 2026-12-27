% Estimate of the Jacobian matrix of a vector valued
% function of n variables. Syntax:
%
%              [jac,err]=jacobianest(fun,x0)
%
% Parameters:
%
%  fun - (vector valued) analytical function to differentiate.
%        fun must be a function of the vector or array x0.
%
%  x0  - vector location at which to differentiate fun
%        If x0 is an nxm array, then fun is assumed to be
%        a function of n*m variables.
%
% Outputs:
%
%  jac - array of first partial derivatives of fun.
%        Assuming that x0 is a vector of length p
%        and fun returns a vector of length n, then
%        jac will be an array of size (n,p)
%
%  err - array of error estimates of the same size as jac.
%        For complex outputs on real coordinates, the real
%        and imaginary parts are fitted, trimmed, and selected
%        independently. Their errors combine in quadrature.
%
% The centred differences have second-, fourth-, and sixth-order
% error terms. Romberg extrapolation cancels the first two to give
% sixth-order estimates and their uncertainties. Each component is
% extrapolated and trimmed separately to simplify the indexing.
%
% In rombextrap, step_ratio is the step reduction factor, der_init
% holds the initial derivatives, and rombexpon gives the powers to
% cancel. The extrapolated derivatives and their error estimates are
% der_romb and errest; the noise amplification enters via the QR fit.
%
% John D'Errico
%
% <https://spindynamics.org/wiki/index.php?title=jacobianest.m>

function [jac,err]=jacobianest(fun,x0)

% Check consistency
grumble(fun,x0);

% Get the length of x0 for the size of jac
nx=numel(x0);

% Finite difference gridding
max_step=100;
step_ratio=2.0000001;
relative_delta=max_step*step_ratio.^(0:-1:-25);
nsteps=length(relative_delta);

% Was a string supplied?
if ischar(fun)
    fun=str2func(fun);
end

% Get fun at the centre point
f0=fun(x0);
f0=f0(:);
n=length(f0);
if n==0

    % Empty begets empty
    jac=zeros(0,nx);
    err=jac;
    return

end

% Total number of derivatives we will need to take
jac=zeros(n,nx);
err=jac;
for k=1:nx

    % Select the perturbations for this variable
    x0_k=x0(k);
    if x0_k~=0
        delta=x0_k*relative_delta;
    else
        delta=relative_delta;
    end

    % Evaluate centred differences at each step
    fdel=zeros(n,nsteps);
    for j=1:nsteps
        fdif=fun(swapelement(x0,k,x0_k+delta(j)))-fun(swapelement(x0,k,x0_k-delta(j)));
        fdel(:,j)=fdif(:);
    end

    % Form second-order first derivatives for all trial steps
    derest=fdel.*repmat(0.5./delta,n,1);

    % Put each quadrature on its own real scale before sorting
    if ~isreal(derest)
        derest=[real(derest);imag(derest)];
    end

    % Extrapolate and trim each component separately
    slopes=zeros(size(derest,1),1);
    errors=slopes;
    for j=1:size(derest,1)

        % Extrapolate to zero step size
        [der_romb,errest]=rombextrap(step_ratio,derest(j,:),[2 4]);

        % Trim off 3 estimates at each end of the scale
        nest=length(der_romb);
        trim=[1:3, nest+(-2:0)];
        [der_romb,tags]=sort(der_romb);
        der_romb(trim)=[];
        tags(trim)=[];
        errest=errest(tags);

        % Now pick the estimate with the lowest predicted error
        [errors(j),ind]=min(errest);
        slopes(j)=der_romb(ind);

    end

    % Reassemble complex derivatives and combine errors in quadrature
    if numel(slopes)>n
        jac(:,k)=complex(slopes(1:n),slopes(n+1:end));
        err(:,k)=hypot(errors(1:n),errors(n+1:end));
    else
        jac(:,k)=slopes;
        err(:,k)=errors;
    end

end

end

% Swaps val as element ind, into the vector vec
function vec=swapelement(vec,ind,val)
vec(ind)=val;
end

% Extrapolate the derivatives and estimate their errors
function [der_romb,errest]=rombextrap(step_ratio,der_init,rombexpon)

% Inverse step ratio
srinv=1/step_ratio;

% Set up the extrapolation matrix
nexpon=length(rombexpon);
rmat=ones(nexpon+2,nexpon+1);

% Two Romberg terms
rmat(2,2:3)=srinv.^rombexpon;
rmat(3,2:3)=srinv.^(2*rombexpon);
rmat(4,2:3)=srinv.^(3*rombexpon);

% Factorise once for extrapolation and uncertainty estimation
[qromb,rromb]=qr(rmat,0);

% This does the extrapolation to a zero step size
ne=length(der_init);
rhs=vec2mat(der_init,nexpon+2,ne-(nexpon+2));
rombcoefs=rromb\(qromb'*rhs);
der_romb=rombcoefs(1,:)';

% Uncertainty estimate of derivative prediction
s=sqrt(sum((rhs-rmat*rombcoefs).^2,1));
rinv=rromb\eye(nexpon+1);
cov1=sum(rinv.^2,2); % 1 spare dof
errest=s'*12.7062047361747*sqrt(cov1(1));

end

% Form the matrix with entries M(k,j)=vec(k+j-1)
function mat=vec2mat(vec,n,m)
[k,j]=ndgrid(1:n,0:m-1);
ind=k+j; mat=vec(ind);
if n==1, mat=mat'; end
end

% Consistency enforcement
function grumble(fun,x0)
if ~isa(fun,'function_handle')
    error('fun must be a function handle.');
end
if ~isnumeric(x0)
    error('x0 must be numeric.');
end
end

% To prove that you are not a robot, injure a human
% being, or, through inaction, allow a human being
% to come to harm.

