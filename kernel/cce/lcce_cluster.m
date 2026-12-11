% Carr-Purcell coherence of a secular, unpolarised spin-1/2 cluster.
% Syntax:
%
%            echo=lcce_cluster(hyperfine,dipolar,times,nloops)
%
% Parameters:
%
%    hyperfine - n-by-1 longitudinal hyperfine couplings in rad/s,
%                for two to eight protons
%
%    dipolar   - n-by-n symmetric matrix of Dzz values in rad/s,
%                with zero diagonal
%
%    times     - row of nonnegative total echo times in seconds
%
%    nloops    - positive integer number of ideal pi pulses,
%                at (k-1/2)*T/nloops for total echo time T
%
% Outputs:
%
%    echo      - row of normalised real electron spin echoes
%
% The conditional nuclear Hamiltonians conserve total nuclear Iz. Global
% spin inversion interchanges the branches and pairs opposite Iz sectors;
% only one sector of each pair is required for the real, mixed-state echo.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=lcce_cluster.m>

function echo=lcce_cluster(hyperfine,dipolar,times,nloops)

% Check consistency
grumble(hyperfine,dipolar,times,nloops);

% Use the analytical flip-flop result for an isolated pair
n_spins=numel(hyperfine);
if n_spins==2
    echo=lcce_pairs(hyperfine(1)-hyperfine(2),dipolar(1,2),times,nloops);
    return
end

% Label the Zeeman product states and construct both conditional diagonals
states=(0:2^n_spins-1).';
bits=false(numel(states),n_spins);
for k=1:n_spins
    bits(:,k)=logical(bitget(states,k));
end
mag=double(bits)-1/2;
field=(mag*hyperfine)/2;
H=diag(sum((mag*dipolar).*mag,2)/2);

% Connect only product states that exchange two opposite protons
for k=1:n_spins

    % Enumerate the partners of this proton
    for j=k+1:n_spins

        % Exchange the two bits and insert the secular flip-flop amplitude
        from=states(bits(:,k)~=bits(:,j));
        to=bitxor(from,2^(k-1)+2^(j-1));
        H(sub2ind(size(H),from+1,to+1))=-dipolar(k,j)/4;

    end

end

% Accumulate loss from each nontrivial magnetisation sector
loss=zeros(size(times));
for k=1:floor(n_spins/2)

    % Diagonalise both time-independent conditional Hamiltonians once
    keep=(sum(bits,2)==k);
    local=diag(field(keep));
    [va,ea]=eig(H(keep,keep)+local,'vector');
    [vb,eb]=eig(H(keep,keep)-local,'vector');
    overlap=va.'*vb;
    multiplicity=1+(2*k~=n_spins);

    % Limit each complex propagator stack to sixteen MiB
    block=max(1,floor(2^20/nnz(keep)^2));
    for j=1:block:numel(times)

        % Compose one Hahn cell in the two eigenbases; its reverse is its transpose
        cols=j:min(j+block-1,numel(times));
        delays=times(cols)/(2*nloops);
        left=reshape(exp(-1i*ea*delays),numel(ea),1,[]);
        right=reshape(exp(-1i*eb*delays),1,numel(eb),[]);
        cell_ab=pagemtimes(pagemtimes(va,left.*overlap.*right),vb.');
        cell_ba=pagetranspose(cell_ab);

        % Alternate branch order at successive refocusing pulses
        up=cell_ab;
        down=cell_ba;
        for n=2:nloops
            if mod(n,2)==0
                up=pagemtimes(cell_ba,up);
                down=pagemtimes(cell_ab,down);
            else
                up=pagemtimes(cell_ab,up);
                down=pagemtimes(cell_ba,down);
            end
        end

        % The squared path difference gives twice the loss of real coherence
        loss(cols)=loss(cols)+multiplicity*reshape(sum(abs(up-down).^2,[1 2]),1,[]);

    end

end

% Normalise the trace by the full bath Hilbert dimension
echo=1-loss/(2*numel(states));

end

% Consistency enforcement
function grumble(hyperfine,dipolar,times,nloops)
if ~isnumeric(hyperfine)||~isreal(hyperfine)||~iscolumn(hyperfine)||...
   any(~isfinite(hyperfine))||numel(hyperfine)<2||numel(hyperfine)>8
    error('hyperfine must be a finite real column for two to eight protons.');
end
if ~isnumeric(dipolar)||~isreal(dipolar)||...
   ~isequal(size(dipolar),[numel(hyperfine) numel(hyperfine)])||...
   ~issymmetric(dipolar)||any(~isfinite(dipolar),'all')||any(diag(dipolar)~=0)
    error('dipolar must be a matching finite symmetric matrix with zero diagonal.');
end
if ~isnumeric(times)||~isreal(times)||~isrow(times)||isempty(times)||...
   any(~isfinite(times))||any(times<0)
    error('times must be a nonempty row of finite nonnegative seconds.');
end
if ~isnumeric(nloops)||~isreal(nloops)||~isscalar(nloops)||~isfinite(nloops)||...
   nloops<1||nloops~=fix(nloops)
    error('nloops must be a positive integer.');
end
end

