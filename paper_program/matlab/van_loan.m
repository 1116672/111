function [Phi, Qd] = van_loan(F, Qc, T)
% Van Loan 方法：连续模型 (F, Qc) 的精确离散化
n = size(F, 1);
A = [-F, Qc; zeros(n), F'];
B = expm(A*T);
Phi = B(n+1:end, n+1:end)';
Qd  = Phi*B(1:n, n+1:end);
Qd  = 0.5*(Qd + Qd');
end
