% Tests of basic product and commutation relations between
% bosonic operators.
%
% ilya.kuprov@weizmann.ac.il

function commutation_5()

% Random dimension
nlevels=5+randi(20);

% Accuracy threshold
acc=10*nlevels*eps('double');

% Weyl operators
A=weyl(nlevels);

% Product test
scale=norm(A.n,'fro');
err=norm(A.c*A.a-A.n,'fro');
if ~isfinite(scale)||(scale<=0)||~(err/scale<=acc)
    error('Bosonic operator product test FAILED.');
else
    disp('Bosonic operator product test PASSED.');
end

% Exact commutator test
scales=[norm(A.c,'fro') norm(A.a,'fro')];
errs=[norm(comm(A.n,A.c)-A.c,'fro') norm(comm(A.n,A.a)+A.a,'fro')];
if ~all(isfinite(scales)&(scales>0))||~all(errs./scales<=acc)
    error('Bosonic operator commutation test 1 FAILED.');
else
    disp('Bosonic operator commutation test 1 PASSED.');
end

% Boundary commutator test
C=comm(A.a,A.c); C(end,end)=1;
scale=norm(A.u,'fro');
err=norm(C-A.u,'fro');
if ~isfinite(scale)||(scale<=0)||~(err/scale<=acc)
    error('Bosonic operator commutation test 2 FAILED.');
else
    disp('Bosonic operator commutation test 2 PASSED.');
end

% Bosonic monomials
B=boson_mono(nlevels);

% Exact commutator test
for n=1:numel(B)

    % Physical indices
    [k,q]=lin2kq(nlevels,n,1);

    % Deviation norm testing
    scale=norm(B{n},'fro');
    err=norm(comm(A.n,B{n})-(k-q)*B{n},'fro');
    if ~isfinite(scale)||(scale<=0)||~(err/scale<=acc)
        error('Bosonic operator commutation test 3 FAILED.');
    end

end
disp('Bosonic operator commutation test 3 PASSED.');

end

