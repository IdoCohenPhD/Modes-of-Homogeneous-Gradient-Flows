close all;
clear all;
clc;


%% load data and define path
load ./eigenpairs/eigenFun2DNewmann_1_5.mat
addpath('./pLaplace');
p = 1.5;

%% initial flow and elemntary characterizations
f = eigenFun2DNewmann_1;
[row,col] = size(f);                    %size of the signal
h=figure(30);imshow(f,[])                 %showing the signal f for the article
h.InnerPosition(3)=col;                 %adjust the window to the image
h.InnerPosition(4)=...
    floor(h.InnerPosition(3)*90/64);    %adjust the window to the image
ha = gca;set(ha,'position',[0 0 1 1]);  %adjust the window to the image [left bottom width height]
h = gcf;set(h,'color','w');             %something with the frame maybe...
drawnow;                                %draw now

ut = lapi(f,p);
eigenval = ut(:)'*f(:)/norm(f(:))^2
Text = 1/eigenval/(p-2)


u = f;                                  %initializing u as
%u = u + randn(size(f));
u = u - mean(u(:));
numItr = 20000;
uT = zeros(length(u(:)), numItr);
ut = lapi(u,p);
% adaptive = -11;
Trun = 0;
% delta = 0.0001;
Tvec = 0;
%% p-flow
for iii = 1:1:numItr
    uT(:,iii)=u(:);
    ut = lapi(u,p);

    dt = 0.0001+iii*(0.001-0.0001)/numItr;
    u = u+ut*dt;
    diff = u(:)-uT(:,iii);
    Tvec = [Tvec,-(norm(diff)^2)/(diff'*uT(:,iii))];
%     Tvec = [Tvec,-dt*(norm(ut(:))^2)/(ut(:)'*u(:))];
%     u = u+ut*dt;    
    Trun = Trun+dt;

    if(mod(iii,numItr/10)==0)
        figure(26);imagesc(u);colorbar;drawnow;
    end
end

figure();plot(resample(uT(1,:),cumsum(Tvec(1:1:end-1))));
for iii = 1:1:length(u(:))
    [uT(iii,:),tre] = resample(uT(iii,:),cumsum(Tvec(1:1:end-1)));
end
delta = tre(2)
Trun
%%
Psi0 = uT(:,1:1:end-1);
Psi1 = uT(:,2:1:end);

[Ux,Sx,Vx] = svd(Psi0,'econ');

%%
r = 20;
Uxr = Ux(:,[1:1:r]);Vxr = Vx(:,[1:1:r]);Sxr = Sx(1:1:r,1:1:r);
X = Uxr'*Psi0;Y = Uxr'*Psi1;
F = sylvester(X*X',X*X',X*Y'+Y*X');
% F = Y*Vxr*inv(Sxr);
% A = Psi1*Vx*inv(Sx)*Ux';

[V,D,W] = eig(F);
Mu20 = diag(D);
Mu = Mu20;
fr = Uxr'*f(:);

coe = inv(V)*fr;


fkova = Uxr*fr;
figure(100);imagesc(real(reshape(fkova,row,col)));colorbar;title('sh')
figure(101);imagesc(real(reshape(fkova,row,col)-f));colorbar;title('re')

phi = Uxr*V*diag(coe);
% newMu = diag(phi'*A*phi)./diag(phi'*phi)
% newMu = real(newMu);
% lambdaTilde = 0;
    Lam = 0;
    for iii=1:1:r
        phiRe = real(reshape(phi(:,iii),row,col));
        pLapPhi = lapi(phiRe,p);
        lambdaTilde(iii) = norm(pLapPhi(:))^2/(pLapPhi(:)'*phiRe(:));
        Lam(iii) = (1-Mu(iii))*lambdaTilde(iii)/delta;
    end  
%     lambdaTilde

T =1/(p-2)./real(Lam)
ampli = abs(diag(phi'*phi));
[sortAmp,indAmp] = sort(ampli);
ampli20 = sortAmp;
T20 = T(indAmp);
Mu20 = Mu20(indAmp);
Lam20 = Lam(indAmp);
nsf = norm(f(:))^2;


%%
lw = 8; fsz = 80; resh = 1024; resw = 2048;epsilIdox = 1e-3;epsilIdoy = 4e-5;
axLeft = 450;axBottom=200;axWidth=1400;axHeight=800;
fig = figure(9001);
plot(Mu20,ampli20,'d','LineWidth',8,'MarkerSize',40);hold on;drawnow;
plot(1-delta,norm(f(:))^2,'kd','LineWidth',8,'MarkerSize',40);hold off;drawnow;
lines = get(gca,'Children');drawnow;
lines = lines([2:1:end,1]);drawnow;
set(gca,'Children',lines);drawnow;
set(fig,'defaulttextinterpreter','latex');drawnow;
set(gca,'TickLabelInterpreter','latex');drawnow;
set(gca,'fontsize',fsz);drawnow;

legend({'Ref','$r=20$'},...
        'interpreter','latex','fontsize',fsz,'Location','northwest');    
grid on;
addpath('../');

curax = gca;
curax.XTick = sort([curax.XTick,1-delta]);
ind = find(curax.XTick==1-delta);
curax.XTickLabel(ind) = {'$\mu$'};
curax.YTick = sort([curax.YTick,norm(f(:))^2]);
curax.YTickLabel(4) = {'$||f||^2$'};
newax = axes();grid on;
newax.Units = 'normalized';
newax.Position = [0.6860 0.2681 0.1938 0.1907];
box on;
copyobj(curax.Children,newax);
newax.XTickLabel = {'$\mu - \epsilon_x$','$\mu$','$\mu + \epsilon_x$'};
newax.XTick = [1-delta - epsilIdox,1-delta,1-delta + epsilIdox];
newax.XLim = [1-delta - 1.2*epsilIdox,1-delta + 1.2*epsilIdox];

newax.YTickLabel = {'$||f||^2-\epsilon_y$','$||f||^2$','$||f||^2 + \epsilon_y$'};
newax.YTick = [norm(f(:))^2 - epsilIdoy,norm(f(:))^2,norm(f(:))^2 + epsilIdoy];
newax.YLim = [norm(f(:))^2 - 1.2*epsilIdoy,norm(f(:))^2 + 1.2*epsilIdoy];
set(newax,'FontSize',50)
set(newax,'TickLabelInterpreter','latex')

write_pdf_New_Image(['discreteMuSpec_Blind'],fig,resw,resh)
fig = figure(301);
plot(T20(end),ampli20(end),'d','LineWidth',8,'MarkerSize',40);hold on;
plot(Text,nsf,'kd','LineWidth',8,'MarkerSize',40);
hold off;
lines = get(gca,'Children');
lines = lines([2:1:end,1]);
set(gca,'Children',lines);
set(fig,'defaulttextinterpreter','latex');
set(gca,'TickLabelInterpreter','latex');
set(gca,'fontsize',fsz);
axis([Text-1.4*epsilIdox,Text+1.4*epsilIdox,nsf-1.4*epsilIdoy,nsf+1.4*epsilIdoy])
set(gca,'XTick',[Text-epsilIdox,Text,Text+epsilIdox]);
set(gca,'XTickLabel',{'$T_{ext}-\epsilon_x$','$T_{ext}$','$T_{ext}+\epsilon_x$'});
set(gca,'YTick',[nsf-epsilIdoy,nsf,nsf+epsilIdoy]);
set(gca,'YTickLabel',{'$||f||^2-\epsilon_y$','$||f||^2$','$||f||^2+\epsilon_y$'});


legend({'Ref','$r=20$'},...
        'interpreter','latex','fontsize',fsz,'Location','northwest');    
grid on;
addpath('../');
write_pdf_New_Image(['discretePSpec_Blind'],fig,resw,resh)
%%
data = num2str([ampli20(end:-1:end-4),Mu20(end:-1:end-4),T20(end:-1:end-4)',Lam20(end:-1:end-4)']);