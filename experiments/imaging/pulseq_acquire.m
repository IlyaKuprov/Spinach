% Replays a resonant proton Pulseq sequence in the imaging context.
% Syntax:
%
%              out=imaging(spin_system,@pulseq_acquire,parameters)
%
% Parameters:
%
%    parameters.seq      - unmodified output of pulseq_read
%    parameters.max_step - positive maximum ramp step in seconds
%    parameters.spins    - {'1H'}, with parameters.offset=0
%    parameters.rho0     - initial column state, spin index fastest
%    parameters.coil     - receiver column, use an L- coil for M+
%
% The imaging context supplies the states (directly or from phantoms)
% and explicit Liouville matrices H, R, K, G (cell, per T/m), and F.
%
% Outputs:
%
%    out.t     - column of absolute ADC centre times in seconds
%    out.fid   - complex column including negative receiver phase
%    out.block - corresponding column of Pulseq block identifiers
%
% RF is a physical field with negative proton Zeeman sign. Gradients
% use linear ramps and exponential midpoint propagation; check time
% convergence separately from spatial convergence.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=pulseq_acquire.m>

function out=pulseq_acquire(spin_system,parameters,H,R,K,G,F)

% Check consistency
grumble(spin_system,parameters,H,R,K,G,F);

% Build the static and transverse generators
seq=parameters.seq;
rho=parameters.rho0;
drift=H+F+1i*R+1i*K;
space=speye(parameters.spc_dim);
X=kron(space,operator(spin_system,'Lx','1H'));
Y=kron(space,operator(spin_system,'Ly','1H'));
scale=2*pi/spin('1H');

% Allocate only the acquired signal
index=seq.blocks(:,7);
count=sum(seq.adc(index(index>0),2));
out.t=zeros(count,1);
out.fid=complex(zeros(count,1));
out.block=zeros(count,1);
origin=0;
cursor=0;
for n=1:size(seq.blocks,1)

    % Split the block at RF cell edges
    block=seq.blocks(n,:);
    edges=[];
    if block(3)~=0

        % Decode the complex RF envelope in Hz
        rf=seq.rf(block(3),:);
        field=rf(2)*seq.shapes{rf(3)}.*exp(1i*(2*pi*seq.shapes{rf(4)}+rf(8)));
        if rf(5)~=0
            field=field(1);
        end
        edges=rf(6)+rf(9)*(0:numel(field));

    end

    % Collect gradient corners in block time
    axes=find(block(4:6)~=0);
    traps=seq.trap(block(3+axes),:);
    corners=cumsum(traps(:,[6 3 4 5]),2);

    % Mark receiver centres, including single acquisitions
    samples=[];
    if block(7)~=0
        adc=seq.adc(block(7),:);
        samples=adc(4)+adc(3)*((1:adc(2))-0.5);
        receiver=exp(-1i*adc(6));
    end
    nodes=unique([0 block(2) edges corners(:).' samples]);
    detect=ismember(nodes,samples);
    for k=2:numel(nodes)

        % Select the RF cell by its left boundary
        left=nodes(k-1);
        width=nodes(k)-left;
        base=drift;
        if ~isempty(edges)&&(left>=edges(1))&&(left<edges(end))
            value=field(1+floor((left-edges(1))/rf(9)));
            base=base-2*pi*(real(value)*X+imag(value)*Y);
        end

        % Separate the gradient at the start from its change
        change=sparse(size(H,1),size(H,2));
        for j=1:numel(axes)

            % No interpolation across corners or zero-duration ramps
            times=corners(j,:);
            if (left<times(1))||(left>=times(4))||(traps(j,2)==0)
                continue
            end
            grad=scale*traps(j,2)*G{axes(j)};
            if left<times(2)

                % Rising edge
                base=base+((left-times(1))/traps(j,3))*grad;
                change=change+(width/traps(j,3))*grad;

            elseif left<times(3)

                % Plateau
                base=base+grad;

            else

                % Falling edge
                base=base+((times(4)-left)/traps(j,5))*grad;
                change=change-(width/traps(j,5))*grad;

            end

        end

        % Respect the Taylor scaling limit in step on long delays
        duration=width/2e9;
        parts=max(1,ceil(duration*(cheap_norm(base)+cheap_norm(change))/1e4));
        if nnz(change)>0
            parts=max(parts,ceil(duration/parameters.max_step));
        end
        for j=1:parts
            L=base+((j-0.5)/parts)*change;
            rho=step(spin_system,L,rho,duration/parts);
        end

        % Project only after reaching the sample centre
        if detect(k)

            % Record the absolute time and the source block
            cursor=cursor+1;
            out.t(cursor)=(origin+nodes(k))/2e9;
            out.block(cursor)=block(1);
            out.fid(cursor)=receiver*(parameters.coil'*rho);

        end

    end

    % Include idle time in the experiment clock
    origin=origin+block(2);

end

end

% Consistency enforcement
function grumble(spin_system,parameters,H,R,K,G,F)
if ~ismember(spin_system.bas.formalism,{'sphten-liouv','zeeman-liouv'})
    error('Liouville space is required.');
end
if ~isequal(parameters.spins,{'1H'})||~isequal(parameters.offset,0)
    error('a single resonant proton channel is required.');
end
if ~isfield(parameters,'max_step')||~isnumeric(parameters.max_step)||...
   ~isscalar(parameters.max_step)||~isreal(parameters.max_step)||...
   ~isfinite(parameters.max_step)||(parameters.max_step<=0)
    error('parameters.max_step must be a positive finite time in seconds.');
end
if ~isfield(parameters,'seq')||~isstruct(parameters.seq)||...
   ~isscalar(parameters.seq)||~all(isfield(parameters.seq,{'blocks','rf','trap','adc','shapes'}))
    error('parameters.seq must come from pulseq_read.');
end
dim=parameters.spc_dim*spin_system.bas.offsets(end);
if ~isnumeric(H)||~isnumeric(R)||~isnumeric(K)||~isnumeric(F)||...
   ~isequal(size(H),size(R),size(K),size(F),[dim dim])
    error('explicit imaging matrices of matching size are required.');
end
if ~isnumeric(parameters.rho0)||~isnumeric(parameters.coil)||...
   ~isequal(size(parameters.rho0),size(parameters.coil),[dim 1])
    error('initial and receiver states must be matching columns.');
end
if ~iscell(G)||(numel(G)~=3)
    error('three gradient operator slots are required.');
end
for k=1:3
    ids=parameters.seq.blocks(:,3+k);
    if any(parameters.seq.trap(ids(ids>0),2)~=0)&&...
       (~isnumeric(G{k})||~isequal(size(G{k}),[dim dim]))
        error('missing or incompatible gradient operator on axis %d.',k);
    end
end
end

