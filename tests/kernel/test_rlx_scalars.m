% Test: kernel/rlx_scalars | Textbook relaxation with mixed numeric classes
% Checks integer Zeeman frequencies and single-precision distances
% against the same physical inputs in double precision. Syntax:
%
%                 result=test_rlx_scalars()
%
% Outputs:
%
%     result - regression test result with explanatory messages
%
% talos@spindynamics.org

function result=test_rlx_scalars()

% Initialise the test result
result=new_test_result('kernel/rlx_scalars','Textbook relaxation with mixed numeric classes',...
                       'the numeric class of the frequency or distance does not corrupt the rates.');

% Check the fundamental and second harmonic beyond the int32 doubling limit
[r1,r2,t1,t2]=rlx_nqi(1,int32(1.2e9),1e5,0,1e-9);
[a,b,c,d]=rlx_nqi(1,1.2e9,1e5,0,1e-9);
result=test_true(result,'integer frequency',...
                 isequal([r1 r2 t1 t2],[a b c d])&&all(isfinite([t1 t2]))&&min(r1,r2)>0,...
                 'quadrupolar rates and times agree with the double-precision calculation');

% Check the inverse sixth power at a typical electron-proton distance
[r1,r2]=rlx_sbm(1,'1H',single(5),0,0.5,2,1e-8,1e-8,1e-9);
[a,b]=rlx_sbm(1,'1H',5,0,0.5,2,1e-8,1e-8,1e-9);
result=test_true(result,'single distance',...
                 isequal([r1;r2],[a(1) 0;b(1) 0])&&all(isfinite([a(1) b(1)]))&&min(a(1),b(1))>0,...
                 'dipolar rates agree with double precision and contact rates vanish');

end

