close all;
clear all;
clc;


%% load data and define path
addpath('./pLaplace');
p = 1.5;delta = 0.01;numItr = 20000;r = 5;
% p = 1.01;delta = 0.2;numItr = 100000;r = 5;

%% initial flow and elemntary characterizations
f = zeros(600,1);
f(240:1:360) = 1;
f = f-mean(f);
[row,col] = size(f);                    %size of the signal
lengthy = length(f);
h1= figure();movegui('northwest');plot([-lengthy/2:1:lengthy/2-1],f,'LineWidth',8)
set(gca,'YLim',[-0.25,0.85]);
set(gca,'FontSize',80);grid on;
% set(gca,'Ytick',[0:0.25:1]);

% set(gca,'Xtick',[0:20:60]);
% Xtick = get(gca,'Xtick');
% set(gca,'Xtick',[Xtick,Text]);
% XtickLabel = get(gca,'XtickLabel');
% XtickLabel(end) = {'$T_{ext}$'};
% set(gca,'XtickLabel',XtickLabel);
xlim([-300,300])
set(gca,'TickLabelInterpreter','latex')
ylabel('$y$','Interpreter','latex','Position', [-300 0.85],'FontSize',95,'Rotation',0);
xlabel('$x$','Interpreter','latex','Position', [320 -0.175],'FontSize',95);

write_pdf_New_Image(['initPulse'],h1,2000,1000)

drawnow;                                %draw now

ut = lapi(f,p);
eigenval = ut(:)'*f(:)/norm(f(:))^2
Text = 1/eigenval/(p-2)

u = f;                                  %initializing u as
uT = zeros(length(u(:)), numItr);
ut = lapi(u,p);
Trun = 0;


%% p-flow
dtT = 0;
figure(26);movegui('northwest');
for iii = 1:1:numItr
    uT(:,iii)=u(:);
    ut = lapi(u,p);
    dt = -delta*(ut(:)'*u(:))/(norm(ut(:))^2);
    dtT = [dtT,dt];
    Trun = Trun+dt;
    u = u+ut*dt;
    if(mod(iii,1000)==0)
        figure(26);subplot(2,1,1);plot(u);drawnow;
        subplot(2,1,2);plot(ut);drawnow;
    end
end
Trun
%%
dtT = dtT(1:1:end-1);
Psi0 = uT(:,1:1:end-1);
Psi1 = uT(:,2:1:end);

[Ux,Sx,Vx] = svd(Psi0,'econ');
%%
Uxr = Ux(:,[1:1:r]);
Vxr = Vx(:,[1:1:r]);
Sxr = Sx(1:1:r,1:1:r);
X = Uxr'*Psi0;Y = Uxr'*Psi1;

F = sylvester(X*X',X*X',X*Y'+Y*X');

[V,D,W] = eig(F);
Mu = diag(D);
phiAlpha = Uxr*V*diag(inv(V)*Uxr'*f);
phi = phiAlpha;
err = norm(Y-F*X,'fro')


nsf = norm(f)^2;

%%

tTips = cumsum(dtT);
lengthy = length(phi);
%%
N = 100;
[X,Y] = meshgrid(tTips(1:N:end),[-lengthy/2:1:lengthy/2-1]);

modesSDMD = phi;
lamlamNum = Mu.^([0:1:length(tTips)-1]*(2-p));
lamlamNum = lamlamNum.*tTips;
lamlamNum = sum(lamlamNum,2) - sum(tTips);
lamlamDen = (2-p)*norm(tTips)^2;
lamlam = lamlamNum/lamlamDen;
decay = 1+lamlam*(2-p)*tTips;
decay = max(decay,0).^(1/(2-p));
uTreconSDMD = modesSDMD *decay;
figure();movegui('northwest');subplot(1,2,1);imagesc(tTips,[1:1:lengthy],uT);subplot(1,2,2);imagesc(tTips,[1:1:lengthy],uTreconSDMD);sgtitle(['p = ',num2str(p)]);

h1 = figure();movegui('northwest');surf(X,Y,uT(:,1:N:end),'LineStyle','none');
if(p<1.4)
    set(gca,'XTick',[0,10,20]);
    zlabel('$y$','Interpreter','latex','Position', [0 300 0.85],'Rotation',0);
    ylabel('$x$','Interpreter','latex','Position', [0 340 -0.2]);
    xlabel('$t$','Interpreter','latex','Position', [35 -225 -0.25]);
else
    zlabel('$y$','Interpreter','latex','Position', [0 300 0.85],'Rotation',0);
    ylabel('$x$','Interpreter','latex','Position', [0 340 -0.2]);
    xlabel('$t$','Interpreter','latex','Position', [320 -225 -0.25]);
end
set(gca,'TickLabelInterpreter','latex')
set(gca,'ZLim',[-0.3,0.85]);
set(gca,'XLim',[0,tTips(end)]);
set(gca,'FontSize',52);
write_pdf_New_Image(['uT',num2str(p*100)],h1,1000,750)
h1 = figure();surf(X,Y,uTreconSDMD(:,1:N:end),'LineStyle','none');
if(p<1.4)
    set(gca,'XTick',[0,10,20]);
    zlabel('$y$','Interpreter','latex','Position', [0 300 0.85],'Rotation',0);
    ylabel('$x$','Interpreter','latex','Position', [0 340 -0.2]);
    xlabel('$t$','Interpreter','latex','Position', [35 -225 -0.25]);
else
    zlabel('$y$','Interpreter','latex','Position', [0 300 0.85],'Rotation',0);
    ylabel('$x$','Interpreter','latex','Position', [0 340 -0.2]);
    xlabel('$t$','Interpreter','latex','Position', [320 -225 -0.25]);
end
set(gca,'TickLabelInterpreter','latex')
set(gca,'ZLim',[-0.3,0.85]);
set(gca,'XLim',[0,tTips(end)]);
set(gca,'FontSize',52);

write_pdf_New_Image(['uTcons',num2str(p*100)],h1,1000,750)

h1 = figure();surf(X,Y,uTreconSDMD(:,1:N:end)-uT(:,1:N:end),'LineStyle','none');
if(p<1.4)
    set(gca,'XTick',[0,10,20]);
    zlabel('$y$','Interpreter','latex','Position', [0 300 0.85],'Rotation',0);
    ylabel('$x$','Interpreter','latex','Position', [0 340 -0.2]);
    xlabel('$t$','Interpreter','latex','Position', [35 -225 -0.25]);
else
    zlabel('$y$','Interpreter','latex','Position', [0 300 0.85],'Rotation',0);
    ylabel('$x$','Interpreter','latex','Position', [0 340 -0.2]);
    xlabel('$t$','Interpreter','latex','Position', [320 -225 -0.25]);
end
set(gca,'TickLabelInterpreter','latex')
set(gca,'ZLim',[-0.45,0.45]);
set(gca,'ZTick',[-0.4:0.2:0.4]);
set(gca,'XLim',[0,tTips(end)]);
set(gca,'FontSize',52);

write_pdf_New_Image(['uTconsDiff',num2str(p*100)],h1,1000,750)
% for iii=1:1:6
%     subplot(6,1,iii);imagesc(tTips,[1:1:lengthy],modesSDMD(:,ind(iii)) *decay(ind(iii),:));
% end


alpha = sqrt(diag(modesSDMD'*modesSDMD));
[~,ind] = sort(alpha,'descend');


h1 = figure();movegui('northwest');
subplot(1,6,1);plot([-lengthy/2:1:lengthy/2-1],sum(modesSDMD,2),'LineWidth',8);hold on;plot([-lengthy/2:1:lengthy/2-1],f,'--','LineWidth',8);hold off;
% title(['$\alpha = ',num2str(alpha(ind(iii))),'$'],'Interpreter', 'latex')
set(gca,'TickLabelInterpreter','latex')
set(gca,'FontSize',35);grid on;
xlim([-300,300])
ylabel('$y$','Interpreter','latex','Position', [-300 0.85],'Rotation',0);%,'FontSize',95);
xlabel('$x$','Interpreter','latex','Position', [325 -0.37]);%,'FontSize',95);
set(gca,'YLim',[-0.5,0.9]);
set(gca,'YTick',[-0.4:0.2:0.8]);
for iii=2:1:6
    subplot(1,6,iii);plot([-lengthy/2:1:lengthy/2-1],modesSDMD(:,ind(iii-1)),'LineWidth',8);
    title(['$\alpha = ',num2str(alpha(ind(iii-1))),'$'],'Interpreter', 'latex')
    set(gca,'TickLabelInterpreter','latex')
    set(gca,'FontSize',35);grid on;
    xlim([-300,300])
    
    set(gca,'YLim',[-0.5,0.9]);
    set(gca,'YTick',[-0.4:0.2:0.8]);
end
write_pdf_New_Image(['modes',num2str(p*100)],h1,3204,430)

h1=figure();movegui('northwest');
for iii=1:1:5
    temp = modesSDMD(:,ind(iii)) *decay(ind(iii),:);
    subplot(1,5,iii);surf(X,Y,temp(:,1:N:end),'LineStyle','none'); %title(['$\alpha = ',num2str(alpha(ind(iii))),', \mu = ',num2str(Mu(ind(iii))),', \lambda = ',num2str(lamlam(ind(iii))),'$'],'Interpreter', 'latex')
    title(['$\alpha = ',num2str(alpha(ind(iii))),'$'],'Interpreter', 'latex')
    set(gca,'TickLabelInterpreter','latex')
    set(gca,'ZLim',[-0.6,0.85]);
    set(gca,'XLim',[0,tTips(end)]);
    
    set(gca,'FontSize',35);
    if(p<1.4)
        if(iii==1)
            set(gca,'XTick',[0,10,20]);
            zlabel('$y$','Interpreter','latex','Position', [0 300 0.85],'Rotation',0);
            ylabel('$x$','Interpreter','latex','Position', [0 340 -0.5]);
            xlabel('$t$','Interpreter','latex','Position', [35 -225 -0.6]);
        end
    else
        if(iii==1)
            zlabel('$y$','Interpreter','latex','Position', [0 300 0.85],'Rotation',0);
            ylabel('$x$','Interpreter','latex','Position', [0 340 -0.5]);
            xlabel('$t$','Interpreter','latex','Position', [320 -225 -0.6]);
        end
    end
end

% set(gca,'FontSize',80);grid on;
% set(gca,'Ytick',[0:0.25:1]);

% set(gca,'Xtick',[0:20:60]);
% Xtick = get(gca,'Xtick');
% set(gca,'Xtick',[Xtick,Text]);
% XtickLabel = get(gca,'XtickLabel');
% XtickLabel(end) = {'$T_{ext}$'};
% set(gca,'XtickLabel',XtickLabel);
% xlim([0,Text])

write_pdf_New_Image(['modes3D',num2str(p*100)],h1,3204,500)

