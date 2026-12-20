% Product action tests for irreducible spherical tensor
% operators and orthogonalised bosonic monomials.
%
% ilya.kuprov@weizmann.ac.il

function expansions()

% Random level counts
spin_mult=1+randi(9);
bos_nlevels=2+randi(8);

% Monomials and ISTs
T=irr_sph_ten(spin_mult);
B=boson_ortho(bos_nlevels);

% Multiplication tables
[ist_PTL,ist_PTR]=ist_product_table(spin_mult);
[bos_PTL,bos_PTR]=bos_product_table(bos_nlevels);

% Check the IST norms before division
t_norms=cellfun(@(op)norm(op,'fro'),T);
if ~all(isfinite(t_norms)&(t_norms>0),'all')
    error('IST product action table test FAILED.');
end

% Compare left and right actions
for n=1:numel(T)

    % Test the action on each irreducible spherical tensor
    for m=1:numel(T)

        % Left side product action
        LSPA_table=zeros(spin_mult,spin_mult);
        pt=ist_PTL((ist_PTL(:,1)==n)&(ist_PTL(:,2)==m),:);
        for k=1:size(pt,1)
            LSPA_table=LSPA_table+pt(k,4)*T{pt(k,3)}/t_norms(pt(k,3));
        end
        LSPA_known=T{n}*T{m}/t_norms(m);

        % Right side product action
        RSPA_table=zeros(spin_mult,spin_mult);
        pt=ist_PTR((ist_PTR(:,1)==n)&(ist_PTR(:,2)==m),:);
        for k=1:size(pt,1)
            RSPA_table=RSPA_table+pt(k,4)*T{pt(k,3)}/t_norms(pt(k,3));
        end
        RSPA_known=T{m}*T{n}/t_norms(m);

        % Accuracy tests
        norm_diff_a=norm(LSPA_table-LSPA_known,'fro');
        norm_diff_b=norm(RSPA_table-RSPA_known,'fro');
        norm_scale=t_norms(m); tol=sqrt(eps);
        if ~all([norm_diff_a norm_diff_b]/norm_scale<=tol)
            error('IST product action table test FAILED.');
        end

    end

end
disp('IST product action table test PASSED.');

% Check the bosonic basis norms before division
b_norms=cellfun(@(op)norm(op,'fro'),B);
if ~all(isfinite(b_norms)&(b_norms>0),'all')
    error('BM product action table test FAILED.');
end

% Compare left and right actions
for n=1:numel(B)

    % Test the action on each bosonic monomial
    for m=1:numel(B)

        % Left side product action
        LSPA_table=zeros(bos_nlevels,bos_nlevels);
        for k=1:numel(B)
            LSPA_table=LSPA_table+bos_PTL(n,m,k)*B{k}/b_norms(k);
        end
        LSPA_known=B{n}*B{m}/b_norms(m);

        % Right side product action
        RSPA_table=zeros(bos_nlevels,bos_nlevels);
        for k=1:numel(B)
            RSPA_table=RSPA_table+bos_PTR(n,m,k)*B{k}/b_norms(k);
        end
        RSPA_known=B{m}*B{n}/b_norms(m);

        % Accuracy tests
        norm_diff_a=norm(LSPA_table-LSPA_known,'fro');
        norm_diff_b=norm(RSPA_table-RSPA_known,'fro');
        norm_scale=b_norms(m); tol=sqrt(eps);
        if ~all([norm_diff_a norm_diff_b]/norm_scale<=tol)
            error('BM product action table test FAILED.');
        end

    end

end
disp('BM product action table test PASSED.');

end

