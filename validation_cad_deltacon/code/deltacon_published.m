% DeltaCon0 of the published tables 4 to 6 (Koutra et al., SDM 2013), computed with the authors' own Matlab code.
% The authors' code may not be redistributed: download http://web.eecs.umich.edu/~dkoutra/CODE/deltacon.zip first.
% usage: octave --no-gui -q deltacon_published.m <folder that contains DeltaCon.m>
addpath(argv(){1});
function A=mk(n,E), A=zeros(n); for k=1:size(E,1), w=1; if size(E,2)>2, w=E(k,3); end; A(E(k,1)+1,E(k,2)+1)=w; A(E(k,2)+1,E(k,1)+1)=w; end, end
function A=rmv(A,e), A(e(1)+1,e(2)+1)=0; A(e(2)+1,e(1)+1)=0; end
function A=wt(A,e,w), A(e(1)+1,e(2)+1)=w; A(e(2)+1,e(1)+1)=w; end
% their inverse_LBP, their distance formula and 0.01 scale, weights kept (DeltaCon.m sets them to 1)
function s=simw(A,B), n=size(A,1); a=inverse_LBP(sparse(A),n)*.01; b=inverse_LBP(sparse(B),n)*.01; s=1/(1+sqrt(sum(sum((sqrt(a)-sqrt(b)).^2)))); end
function s=simd(A,B), s=full(DeltaCon('matFiles','naive',sparse(A),sparse(B),.1)); end
[x,~,~,~]=DeltaCon('edge','naive',[argv(){1} '/GRAPHS/rKron5_1.txt'],[argv(){1} '/GRAPHS/erKron5_1.txt'],.1); printf('demo %.10f\n',full(x));
K=nchoosek(0:4,2); B=mk(10,[K;K+5;0 5]); L=mk(10,[K;0 5;5 6;6 7;7 8;8 9]); wh=[0 1;1 2;2 3;3 4;4 0;5 0;5 1;5 2;5 3;5 4]; H=mk(12,[wh;wh+6;1 10;4 7]);
function r=rng(G,brs,k), s0=G; for i=1:size(brs,1), s0=rmv(s0,brs(i,:)); end; [i,j]=find(triu(G)); v=[]; E=[i j]-1; E=E(!ismember(E,sort([1 10;4 7;0 5],2),'rows'),:); C=nchoosek(1:size(E,1),k); for c=1:size(C,1), g=G; for q=1:k, g=rmv(g,E(C(c,q),:)); end; v(end+1)=simd(G,g)-simd(G,s0); end; r=[min(v) max(v)]; end
E0=[0 5];
printf('P1 B10 pub 0.07: %.4f..%.4f, drawn edge b3-b4 %.4f\n',rng(B,E0,1), simd(B,rmv(B,[8 9]))-simd(B,rmv(B,E0)));
printf('P1 L10 pub 0.04: %.4f..%.4f, drawn edge a0-a4 %.4f\n',rng(L,E0,1), simd(L,rmv(L,[0 4]))-simd(L,rmv(L,E0)));
printf('P1 WhB12 pub 0.03: %.4f..%.4f, drawn edge a2-a3 %.4f\n',min(rng(H,[1 10],1)),max(rng(H,[1 10],1)), simd(H,rmv(H,[2 3]))-simd(H,rmv(H,[1 10])));
printf('P1 WhB12 m2 pub 0.07: %.4f..%.4f\n',rng(H,[1 10;4 7],2));
m=rmv(B,[8 9]); mm=rmv(B,E0); w5=wt(B,E0,5); w2=wt(B,E0,2); P={B,m,B,w5,.09;mm,B,mm,w5,.10;B,m,w5,w2,.06;w5,w2,w5,mm,.10;w5,w2,w5,B,.03};
for i=1:5, printf('P2 pub %.2f: %.4f\n',P{i,5},simw(P{i,1},P{i,2})-simw(P{i,3},P{i,4})); end
rand('seed',1);
for n=[5 100], KK=nchoosek(0:n-1,2); c=[(0:n-1)' mod(1:n,n)']; G={mk(n,KK),mk(n,c),mk(n,c(1:n-1,:)),mk(n,[zeros(n-1,1) (1:n-1)'])}; ed={KK,c,c(1:n-1,:),[zeros(n-1,1) (1:n-1)']}; s=[];
 for i=1:4, e=ed{i}; if n==5, v=[]; for q=1:size(e,1), v(q)=simd(G{i},rmv(G{i},e(q,:))); end; lo(i)=min(v);hi(i)=max(v); else s(i)=simd(G{i},rmv(G{i},e(ceil(end/2),:))); end, end
 if n==5, printf('P3 n=5 pub .03 .03 .003: ranges'); for i=1:3, printf(' [%.4f %.4f]',lo(i)-hi(i+1),hi(i)-lo(i+1)); end; else printf('P3 n=100 pub .03 1e-4 .05: %.5f %.5f %.5f',-diff(s)); s=[]; for i=1:4, e=ed{i}; z=[]; for q=1:20, g=G{i}; o=randperm(size(e,1))(1:10); for k=o, g=rmv(g,e(k,:)); end; z(q)=simd(G{i},g); end; s(i)=mean(z); end; printf('\nP3 m10 pub .10 .001 .13: %.4f %.4f %.4f',-diff(s)); end; printf('\n'); end
