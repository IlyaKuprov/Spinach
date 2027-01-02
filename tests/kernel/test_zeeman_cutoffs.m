% Test: kernel/zeeman_cutoffs | Trace-normalised Zeeman propagation
% Checks a weak proton signal with two spectators and the shape
% of the integral when screening removes every source. Syntax:
%
%                    result=test_zeeman_cutoffs()
%
% Outputs:
%
%     result - transverse magnetisation and empty-integral checks
%
% At dimension eight the nonzero entries of Lx/d and Lz/d have
% magnitude 1/16. Weight 4*t puts each at t/4, between the scaled
% cutoff t/8 and t. The vector 1-norm of Lx/d is 1/2, so weight
% 1.5*t puts the whole source at 3*t/4. Signals are compared per
% unit preparation weight.
%
% talos@spindynamics.org

function result=test_zeeman_cutoffs()

% A ninety-degree pulse sends Lz to Lx with mean square one quarter
result=new_test_result('kernel/zeeman_cutoffs','Trace-normalised Zeeman propagation',...
                       'Spectators must not push occupied states below the numerical cutoffs.');
sys.magnet=1;
sys.isotopes={'1H','13C','13C'};
bas.approximation={'none'};

% Force the Hilbert commutator series on a tiny deviation
bas.formalism='zeeman-hilb';
s=test_spin_system(sys,struct(),bas);
s.tols.small_matrix=0;
H=operator(s,'Ly',1);
coil=coil_state(s,'Lx',1);
rho=state(s,'Lz',1);
weight=4*eps('double');
signal=hdot(coil,step(s,H,weight*rho,pi/2));
result=test_close(result,'commutator series',signal/weight,0.25,1e-12,0,...
                  'scale before rounding the input matrix');

% The sole Hilbert sector must survive screening
weight=4*s.tols.irrep_drop;
blocks=reduce(s,H,weight*rho);
result=test_true(result,'Hilbert populations',isscalar(blocks),...
                 'the identity projector contains the entire state');

% Check source screening in Liouville space
bas.formalism='zeeman-liouv';
s=test_spin_system(sys,struct(),bas);
rho=state(s,'Lx',1);
coil=coil_state(s,'Lx',1);
L=sparse(numel(rho),numel(rho));
weight=1.5*s.tols.irrep_drop;
out=evolution(s,L,[],weight*rho,1,1,'final');
result=test_close(result,'Liouville populations',coil'*out/weight,0.25,1e-12,0,...
                  'retain a weak source without destination screening');

% Test isolated coordinates with trajectory sampling and path tracing
s.tols.merge_dim=1;
s.tols.subs_drop=1e-6;
s.tols.zte_tol=s.tols.subs_drop;
weight=4*s.tols.zte_tol;
s.sys.enable={'zte'};
P=zte(s,L,weight*rho);
result=test_close(result,'zero tracks',coil'*P*(P'*rho),0.25,1e-12,0,...
                  'all occupied Zeeman coherences must survive sampling');
out=evolution(s,L,[],weight*rho,1,1,'final');
result=test_close(result,'path tracing and cleanup',coil'*out/weight,0.25,1e-12,0,...
                  'the disconnected coherences must add up to the full signal');

% With no surviving blocks each coil and source still needs its own integral
blank=sparse(numel(rho),3);
out=evolution(s,-1i*speye(numel(rho)),[coil coil],blank,[],[],'total');
result=test_close(result,'empty integral',out,zeros(2,3),0,0,...
                  'two coils and three empty sources must give six exact zeros');

end

