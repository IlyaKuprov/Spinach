% Sums buffered tensor trains in a single tensor train using
% AMEn algorithm. Syntax:
%
%                      y=amensum(x,tol,opts)
%
% Parameters:
%
%    x   - ttclass with buffered rank-one tensors
%
%    tol - relative Frobenius error target, e.g. 1e-10
%
% The opts field is optional:
%
%    opts.max_swp - maximum number of iterations
%
%    opts.init_guess_rank - rank of the initial guess
%
%    opts.enrichment_rank - rank of the enrichment
%
%    opts.verb            - verbosity switch
%
% Outputs:
%
%    y   - ttclass with a single tensor train
%
% Note: small core updates or the sweep limit can stop AMEn
% before the target is met. A warning is issued even at zero
% verbosity if the final Frobenius error exceeds tol*||x||.
% An inconclusive bounded check also warns. The tolerance
% field stores a scaled target, not the measured error.
%
% d.savosyanov@soton.ac.uk
% sergey.v.dolgov@gmail.com
%
% <https://spindynamics.org/wiki/index.php?title=ttclass/amensum.m>

function y=amensum(x,tol,opts)

% Process options
if ~exist('opts','var'), opts=struct; end
if ~isfield(opts, 'max_swp');         opts.max_swp=100;       end
if ~isfield(opts, 'init_guess_rank'); opts.init_guess_rank=2; end
if ~isfield(opts, 'enrichment_rank'); opts.enrichment_rank=4; end
if ~isfield(opts, 'verb');            opts.verb=0;            end

% Read tensor train sizes and ranks
[d,N]=size(x.cores); sz=x.sizes; rnk=x.ranks;

% Proceed a CP format and a sum of TT formats separately
if all(all(rnk==1))

    % Convert ttclass to CP format
    X=cell(d,1);
    for k=1:d
        X{k,1}=zeros(sz(k,1), sz(k,2),N);
        for n=1:N
            X{k,1}(:,:,n)=reshape(x.cores{k,n}, [sz(k,1),sz(k,2),1]);
        end
    end

    % Generate a random initial guess
    [y,~]=ttort(rand(x, opts.init_guess_rank),-1);

    % Generate a random enrichment if requested
    if opts.enrichment_rank>0
        [z,~]=ttort(rand(x, opts.enrichment_rank),-1);
    end

    % Precompute interfaces of projections Y'X Z'X and Z'Y
    yx=cell(d+1,1); yx{1}=ones(1,N); yx{d+1}=ones(N,1);

    % Initialise enrichment interfaces
    if opts.enrichment_rank>0

        % Set boundary values for both enrichment projections
        zx=cell(d+1,1); zx{1}=ones(1,N); zx{d+1}=ones(N,1);
        zy=cell(d+1,1); zy{1}=1; zy{d+1}=1;

    end

    % Build right projection interfaces and record the contraction scales
    nrm=ones(d,1);
    for k=d:-1:2

        % Contract the solution and enrichment cores from the right
        yx{k}=step_tt_by_cp(yx{k+1},y.cores{k,1},X{k,1},-1);
        if opts.enrichment_rank>0
            zx{k}=step_tt_by_cp(zx{k+1},z.cores{k,1},X{k,1},-1);
            zy{k}=step_tt_by_tt(zy{k+1},z.cores{k,1},y.cores{k,1},-1);
        end

        % Scale both projections by the same norm
        nrm(k)=norm(yx{k},'fro');
        if(nrm(k)>0)
            yx{k}=yx{k}/nrm(k);
            if opts.enrichment_rank>0
                zx{k}=zx{k}/nrm(k);
            end
        end

    end

    % Set initial conditions
    flipped=false; satisfied=false; iter=0;

    % Main iteration cycle
    while ~satisfied

        % Increment the counter
        iter=iter+1;

        % Read current ranks of approximation
        ry=y.ranks; sz=x.sizes;
        if opts.enrichment_rank>0
            rz=z.ranks;
        end

        % The difference between two consecutive iterations
        largest_stepsize=0;

        % Loop over the cores
        for k=1:d

            % Solve local approximation problem
            ynew=local_cp_to_tt(yx{k},yx{k+1},X{k,1},x.coeff);
            nrm(k)=norm(ynew(:),'fro');
            if (nrm(k)>0)
                ynew=ynew/nrm(k);
            else
                nrm(k)=1;
            end

            % Check the convergence
            relative_stepsize=norm(ynew(:)-y.cores{k,1}(:),2)/norm(y.cores{k,1}(:),2);
            largest_stepsize=max(largest_stepsize, relative_stepsize);

            % Run the truncation
            if k<d

                % Truncate the updated core
                Y=reshape(ynew,[ry(k)*sz(k,1)*sz(k,2),ry(k+1)]);
                [U,S,V]=svd(Y, 'econ'); S=diag(S);
                rnew=frob_chop(S,tol*norm(S,2)/sqrt(d));
                U=U(:,1:rnew); V=diag(S(1:rnew))*V(:,1:rnew)';
                ynew=U*V;

            end

            % Prepare error update and enrichment
            if opts.enrichment_rank>0

                % Project the truncated solution onto Z to form the new error core
                ynew=reshape(ynew, [ry(k)*sz(k,1)*sz(k,2)*ry(k+1), 1]);
                ynew_enrich=reshape(ynew, [ry(k)*sz(k,1)*sz(k,2), ry(k+1)]);
                ynew_enrich=ynew_enrich*zy{k+1};

                % Save crys. We use it in the enrichment of the solution
                yznew=reshape(ynew_enrich, [ry(k), sz(k,1)*sz(k,2)*rz(k+1)]);
                yznew=zy{k}*yznew;
                yznew=reshape(yznew, [rz(k)*sz(k,1)*sz(k,2)*rz(k+1), 1]);
                znew=local_cp_to_tt(zx{k},zx{k+1},X{k,1},x.coeff);
                znew=znew(:)/nrm(k)-yznew;
                znew=reshape(znew, [rz(k)*sz(k,1)*sz(k,2), rz(k+1)]);
                [znew,~]=qr(znew, 0); rz(k+1)=size(znew, 2);
                znew=reshape(znew, [rz(k),sz(k,1),sz(k,2),rz(k+1)]);

                % Run the enrichment
                if k<d

                    % Compute the enrichment core
                    enrichment=local_cp_to_tt(yx{k},zx{k+1},X{k,1},x.coeff);
                    enrichment=enrichment(:)/nrm(k)-ynew_enrich(:);
                    enrichment=reshape(enrichment, [ry(k)*sz(k,1)*sz(k,2), rz(k+1)]);

                    % Enrich and orthogonalise the solution
                    U_enriched=[U, enrichment]; [U,R]=qr(U_enriched, 0);
                    R=R(:, 1:rnew); V=R*V; rnew=size(U,2);

                end

            end

            % Run the updates
            if k<d

                % Save the new block U
                y.cores{k,1}=reshape(U, [ry(k),sz(k,1),sz(k,2),rnew]);

                % Push the non-orthogonal factor forth the chain
                next_core=reshape(y.cores{k+1,1}, [ry(k+1), sz(k+1,1)*sz(k+1,2)*ry(k+2)]);
                next_core=V*next_core;
                y.cores{k+1,1}=reshape(next_core, [rnew,sz(k+1,1),sz(k+1,2),ry(k+2)]);

                % Update the rank
                ry(k+1)=rnew;

                % Update the interfaces
                yx{k+1}=step_tt_by_cp(yx{k},y.cores{k,1},X{k,1},+1);
                nrm(k)=norm(yx{k+1},'fro');
                if (nrm(k)>0)
                    yx{k+1}=yx{k+1}/nrm(k);
                end
                if opts.enrichment_rank>0
                    zx{k+1}=step_tt_by_cp(zx{k},znew,X{k,1},+1);
                    zy{k+1}=step_tt_by_tt(zy{k},znew,y.cores{k,1},+1);
                    if (nrm(k)>0)
                        zx{k+1}=zx{k+1}/nrm(k);
                    end
                end

            else

                % Save the untruncated last core
                y.cores{k,1}=reshape(ynew,[ry(k),sz(k,1),sz(k,2),ry(k+1)]);

            end

        end

        % Reverse the trains
        X=X(d:-1:1); y=revert(y); x=revert(x);
        if opts.enrichment_rank>0
            z=revert(z);
        end

        % Reverse the projections
        yx(2:d)=yx(d:-1:2);
        if opts.enrichment_rank>0
            zx(2:d)=zx(d:-1:2);
            zy(2:d)=zy(d:-1:2);
        end
        for k=2:d
            yx{k}=yx{k}.';
            if opts.enrichment_rank>0
                zx{k}=zx{k}.';
                zy{k}=zy{k}.';
            end
        end
        nrm=nrm(d:-1:1);

        % Mark that we are currently having a flipped TT
        flipped=~flipped;

        % And exit only if the direction is correct
        satisfied=(largest_stepsize<tol)||(iter>=opts.max_swp);

        % Report if necessary
        if opts.verb>0
            fprintf('amensum: iter=%d, max_dx=%3.3e, max_r=%d\n',iter, largest_stepsize, max(y.ranks));
        end

    end

    % Output in the ttclass format
    if flipped
        X=X(d:-1:1);
        y=revert(y);
    end

    % Compare both norms on the same binary scale before restoring magnitudes
    [residual,x_norm,power,bound]=sum_error(X,x.coeff,y.cores,nrm);
    target=tol*x_norm;
    if bound==0

        % The entire residual fits in the common basis
        if residual>target
            warning('spinach:amensum:accuracy',...
                    'Frobenius error %.3e exceeds the target %.3e.',...
                    pow2(residual,power),pow2(target,power));
        end

    elseif (~isfinite(bound))||(residual>target)||...
           (hypot(residual,bound)>tol*hypot(x_norm,bound))

        % Never silently accept a target that the bounded sweep cannot certify
        warning('spinach:amensum:accuracy','Frobenius target not certified by the bounded residual check.');

    end

    % Distribute the norm over the cores
    nrm=exp(sum(log(nrm))/d);
    for k=1:d
        y.cores{k,1}=nrm*y.cores{k,1};
    end
    y.tolerance=exp(d*log(nrm)+log(tol));

else

    % sum of tensor trains
    error('TT not ready yet');

end

end

% Contract the CP sum and the solution in a common orthogonal basis
function [residual,x_norm,power,bound]=sum_error(X,coeff,cores,scales)

% Scale by components because a finite complex coefficient can have infinite modulus
d=numel(X);
N=numel(coeff);
peaks=max(abs(real(coeff)),abs(imag(coeff)));
[weights,powers]=log2([peaks 1]);
peaks(peaks==0)=1;
coeff=coeff./peaks;

% Separate powers of two to prevent overflow or underflow across modes
for k=1:d

    % Keep each CP column near unit norm and carry its exponent separately
    X{k}=reshape(X{k},[],N);
    peaks=max(max(abs(real(X{k})),abs(imag(X{k}))),[],1);
    weights(peaks==0)=0;
    peaks(peaks==0)=1;
    X{k}=X{k}./peaks;
    lengths=vecnorm(X{k},2,1);
    lengths(lengths==0)=1;
    X{k}=X{k}./lengths;

    % Accumulate the column norms with a bounded mantissa
    [fraction,exponent]=log2([peaks scales(k)]);
    [weights,shift]=log2(weights.*fraction.*[lengths 1]);
    powers=powers+exponent+shift;

end

% Give all terms and the normalised train one common binary exponent
power=max(powers(weights~=0));
if isempty(power), power=0; end
active=(weights~=0);
weights=pow2(weights,powers-power);
coeff=coeff.*weights(1:N);

% Label identical suffixes so their prefixes can be added before factorisation
suffix=cell(d,1);
suffix{d}=ones(N,1);
for k=d:-1:2
    [~,~,suffix{k-1}]=unique([X{k}.' suffix{k}],'rows');
end

% Budget one input and one output buffer of physical rows per term
width=sum(cellfun(@(a)size(a,1),X))+sum(cellfun(@numel,cores));
cols=1:N;
cp=coeff;
tt=1;
bound=0;

% Losing a nonzero term on the shared scale precludes certification
if any(active&(weights==0)), bound=Inf; end

% Contract the retained interfaces
for k=1:d

    % Append the next physical mode to both interfaces
    m=size(cp,1);
    p=size(X{k},1);
    r=size(cores{k},4);
    cp=reshape(cp,[m 1 numel(cols)]).*reshape(X{k}(:,cols),[1 p numel(cols)]);
    cp=reshape(cp,[m*p numel(cols)]);
    tt=tt*reshape(cores{k},[size(tt,2) p*r]);
    tt=reshape(tt,[m*p r]);

    % Combine terms with the same remaining factors
    [~,first,groups]=unique(suffix{k}(cols));
    cp=cp*sparse(1:numel(cols),groups,1,numel(cols),numel(first));
    cols=cols(first);
    if k==d, break; end

    % Remove a common isometry and retain all solution directions
    R=qr([tt cp],'econ');
    R=R(any(R,2),:);
    keep=min(size(R,1),r+width);
    tt=R(1:keep,1:r);
    cp=R(1:keep,r+1:end);

    % Omitted rows are orthogonal and their remaining factors have unit norm
    if size(R,1)>keep
        tail=R(keep+1:end,r+1:end);
        bound=hypot(bound,sum(vecnorm(tail,2,1)));
    end

end

% Subtract the vectors before taking either norm
residual=norm(cp-tt*weights(end),2);
x_norm=norm(cp,2);

end

% CP to TT conversion
function ttcore=local_cp_to_tt(left_interface,right_interface,cp,coeff)

% Read sizes
[r1,N1]=size(left_interface);
[N2,r2]=size(right_interface);
[sz1,sz2,Ncp]=size(cp);
[~,Ncf]=size(coeff);
if ~(N1==N2&&N2==Ncp&&Ncp==Ncf)
    error('CP ranks mismatch.');
end
N=Ncf;

% Contract left interface with CP data
left_interface=repmat(left_interface,[sz1*sz2,1]); % [r1*sz1*sz2, N]
cp=reshape(cp,[1,sz1*sz2*N]);
cp=repmat(cp,[r1,1]);                              % [r1,sz1*sz2*N]
cp=reshape(cp,[r1*sz1*sz2, N]);
left_interface=left_interface.*cp;
left_interface=reshape(left_interface,[r1*sz1*sz2,N]);

% Contract right interface with coeff vector
coeff=reshape(coeff,[N,1]);
coeff=repmat(coeff,[1,r2]);
right_interface=right_interface.*coeff;            % [N,r2]

% Contract left and right interfaces
ttcore=left_interface*right_interface;
ttcore=reshape(ttcore,[r1,sz1,sz2,r2]);

end

% TT by CP
function next_interface=step_tt_by_cp(interface, tt, cp, direction)

% Read sizes
[r1,sz1,sz2,r2]=size(tt);
[nn1,nn2,N]=size(cp);
if ~(sz1==nn1&&sz2==nn2)
    error('sizes mismatch.');
end

% Decide direction
switch direction

    case +1

        % Move one core to the right, compute next left interface
        tt=reshape(tt, [r1, sz1*sz2*r2]);
        interface=reshape(interface, [r1,N]);
        next_interface=tt'*interface;
        next_interface=reshape(next_interface, [sz1*sz2*r2, N]);

        % Weight by the CP factors and sum over the mode indices
        cp=reshape(cp, [sz1*sz2,N]);
        cp=repmat(cp, [r2,1]);
        next_interface=next_interface.*cp;
        next_interface=reshape(next_interface, [sz1*sz2, r2*N]);
        next_interface=sum(next_interface, 1);
        next_interface=reshape(next_interface, [r2, N]);

    case -1

        % Move one core to the left, compute next right interface
        tt=reshape(tt, [r1*sz1*sz2, r2]);
        interface=reshape(interface, [N,r2]);
        next_interface=interface*tt';
        next_interface=reshape(next_interface, [N, r1*sz1*sz2]);

        % Weight by the CP factors and sum over the mode indices
        cp=reshape(cp, [sz1*sz2,N]);
        cp=cp.';
        cp=repmat(cp, [r1,1]);
        cp=reshape(cp, [N, r1*sz1*sz2]);
        next_interface=next_interface.*cp;
        next_interface=reshape(next_interface, [N*r1, sz1*sz2]);
        next_interface=sum(next_interface, 2);
        next_interface=reshape(next_interface, [N, r1]);

    otherwise

        % Complain and bomb out
        error('unrecognized direction.');

end

end

% TT by TT
function next_interface=step_tt_by_tt(interface, ttx, tty, direction)

% Read sizes
[rx1,szx1,szx2,rx2]=size(ttx);
[ry1,szy1,szy2,ry2]=size(tty);
if ~(szx1==szy1&&szx2==szy2)
    error('sizes mismatch.');
end
sz1=szx1; sz2=szx2;

% Decide direction
switch direction

    case +1

        % Move one core to the right, compute next left interface
        ttx=reshape(ttx, [rx1, sz1*sz2*rx2]);
        tty=reshape(tty, [ry1*sz1*sz2, ry2]);
        interface=reshape(interface, [rx1, ry1]);
        next_interface=ttx'*interface;
        next_interface=reshape(next_interface, [sz1*sz2, rx2*ry1]);
        next_interface=next_interface.';
        next_interface=reshape(next_interface, [rx2, ry1*sz1*sz2]);

        % Contract the second core
        next_interface=next_interface*tty;
        next_interface=reshape(next_interface, [rx2, ry2]);

    case -1

        % Move one core to the left, compute next right interface
        ttx=reshape(ttx, [rx1, sz1*sz2*rx2]);
        tty=reshape(tty, [ry1*sz1*sz2, ry2]);
        interface=reshape(interface, [ry2, rx2]);
        next_interface=tty*interface;
        next_interface=reshape(next_interface, [ry1, sz1*sz2*rx2]);

        % Contract the first core
        next_interface=next_interface*ttx';
        next_interface=reshape(next_interface, [ry1, rx1]);

    otherwise

        % Complain and bomb out
        error('unrecognized direction.');

end

end

% The doctrine of equality! [...] But there is no more venomous
% poison in existence: for it appears to be preached by justice
% itself, when it is actually the end of justice.
%
% Friedrich Nietzsche

