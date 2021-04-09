close all;
clear all;
clc;

computational = 10;
%% load data and define path

load ./eigenpairs/eigenFun2DNewmann_1_5.mat
addpath('./pLaplace');
p = 1.5;

%% initial flow and elemntary characterizations
f = eigenFun2DNewmann_1;
EF = eigenFun2DNewmann_1;
h0 = figure();imagesc(f);h0.Children.Colormap = jet;
set(gca,'Xtick',[80]);
set(gca,'Ytick',[80]);
h0.InnerPosition(3)=250;%hh=colorbar;hh.FontSize = 40;
drawnow;
h0.InnerPosition(4)=250;%floor(h.InnerPosition(3));
ha = gca;
set(ha,'position',[0 0 1 1]); %[left bottom width height]
write_pdf_New_Image('EF',h0,h0.InnerPosition(3),h0.InnerPosition(4))
rng(41011);
a = 0.3;
disp(['a = ',num2str(a)])
noiseImage = a*randn(size(f));
h1 = figure();imagesc(noiseImage);h1.Children.Colormap = jet;
set(gca,'Xtick',[80]);
set(gca,'Ytick',[80]);
h1.InnerPosition(3)=250;%hh=colorbar;hh.FontSize = 40;
drawnow;
h1.InnerPosition(4)=250;%floor(h.InnerPosition(3));
ha = gca;
set(ha,'position',[0 0 1 1]); %[left bottom width height]
write_pdf_New_Image('noiseImage',h1,h1.InnerPosition(3),h1.InnerPosition(4))
signal2noise = (norm(eigenFun2DNewmann_1(:))/norm(noiseImage(:)))^2;
disp(['SNR = ',num2str(signal2noise)])
f = f+noiseImage;
f = f-mean(f(:));
psnr(f,EF)


[row,col] = size(f);                    %size of the signal
h=figure(30);imshow(f,[])                 %showing the signal f for the article
h.Children.Colormap = jet;
set(gca,'Xtick',[80]);
set(gca,'Ytick',[80]);
h.InnerPosition(3)=col*4;%hh=colorbar;hh.FontSize = 40;
drawnow;
h.InnerPosition(4)=row*4;%floor(h.InnerPosition(3));
ha = gca;
set(ha,'position',[0 0 1 1]); %[left bottom width height]
write_pdf_New_Image('f',h,h.InnerPosition(3),h.InnerPosition(4))



u = f;
delta = 0.1;
numItr = 1e4;
tic

%% p-flow
uT = zeros(length(f(:)),numItr);
for iii=1:1:numItr
    uT(:,iii)=u(:);
    ut = lapi(u,p);
    dt = -delta*((ut(:)'*u(:)))/(norm(ut(:))^2);
    u = u+ut*dt;
    if(mod(iii,1e2)==0)
        figure(26);imagesc(u);colorbar;
    end
end


%%
indItr = [1:1:numItr-1];
%     indItr = [1:1:1000,1001:100:numItr-1];
Psi0 = uT(:,indItr);
Psi1 = uT(:,indItr+1);
[Ux,Sx,Vx] = svd(Psi0,'econ'); %max(Sx(:))
%%
r = 3;
Uxr = Ux(:,[1:1:r]);
Vxr = Vx(:,[1:1:r]);
Sxr = Sx(1:1:r,1:1:r);
X = Uxr'*Psi0;Y = Uxr'*Psi1;
x0 = Uxr'*f(:);
% F = Y*Vxr*inv(Sxr);
F = sylvester(X*X',X*X',X*Y'+Y*X');
A = Psi1*Vx*inv(Sx)*Ux';

[V,D,W] = eig(F); [~,ii] = sort(real(diag(D)),'descend'); D = D(ii,ii); V = V(:,ii);
Mu = diag(D);

figure; plot(real(Mu),imag(Mu),'.','markers',20);

V = real(V)+imag(V);
V = V./vecnorm(V);
%     [V,~,~] = svd(V,'econ');
phi = Uxr*V;
coe = inv(V)*x0;
%     coe = phi'*f(:);
fkova = reshape(phi*coe,row,col);
figure();imshow(fkova,[]);figure();imshow(f-fkova,[]);
%     err = norm(f(:)-fkova(:))

%     disp(['norm on the err ',num2str(norm(err))])

for kkk=1:1:r
    tempPhi = coe(kkk)*reshape(real(phi(:,kkk)),row,col);
    pTempPhi = lapi(reshape(tempPhi,row,col),p);
    lambda = pTempPhi(:)'*tempPhi(:)/norm(tempPhi(:))^2;
    TT(kkk) =  1/lambda/(p-2);
end
figure();stem(TT,coe.^2,'LineWidth',8);
for kkk=1:1:r
    tempPhi = coe(kkk)*reshape(real(phi(:,kkk)),row,col);
    %         pTempPhi = lapi(reshape(tempPhi,row,col),p);
    %         lambda = pTempPhi(:)'*tempPhi(:)/norm(tempPhi(:))^2;
    %         TT(kkk) =  1/lambda/(p-2);
    corr(kkk) = f(:)'* tempPhi(:)/norm(f(:))/norm(tempPhi(:));
end
figure();stem(TT,corr,'LineWidth',8);

toc
%     save('filtering.mat','f','phi','TT','coe');

%%
addpath('../../');
% clear all;
% close all;
% clc;
% load filtering.mat
[row,col] = size(f);                    %size of the signal
% norm(f(:))^2
% norm(coe)^2

%% filtering
h1=figure(701);stem(TT,coe.^2,'LineWidth',16);
set(gca,'FontSize',70);

%% fkova1
filterDMD = TT<60;
fkova1 = reshape(phi*diag(filterDMD)*coe,row,col);
h = figure(81);imshow(fkova1,[]);h.Children.Colormap = jet;
set(gca,'Xtick',[80]);
set(gca,'Ytick',[80]);
h.InnerPosition(3)=col*4;%hh=colorbar;hh.FontSize = 40;
drawnow;
h.InnerPosition(4)=row*4;%floor(h.InnerPosition(3));
ha = gca;
set(ha,'position',[0 0 1 1]); %[left bottom width height]
write_pdf_New_Image('filteredNoise_DMD',h,h.InnerPosition(3),h.InnerPosition(4))
%% fkova2
filterDMD = TT>=60;
fkova2 = reshape(phi*diag(filterDMD)*coe,row,col);
psnr(fkova2,EF)
h = figure(82);imshow(fkova2,[]);h.Children.Colormap = jet;
set(gca,'Xtick',[80]);
set(gca,'Ytick',[80]);
h.InnerPosition(3)=col*4;%hh=colorbar;hh.FontSize = 40;
drawnow;
h.InnerPosition(4)=row*4;%floor(h.InnerPosition(3));
ha = gca;
set(ha,'position',[0 0 1 1]); %[left bottom width height]
write_pdf_New_Image('filteredEF_DMD',h,h.InnerPosition(3),h.InnerPosition(4))
err = norm(fkova2(:)-eigenFun2DNewmann_1(:));
errcorr = fkova2(:)'*eigenFun2DNewmann_1(:)/norm(eigenFun2DNewmann_1(:))/norm(fkova2(:));
disp(['err = ',num2str(err)])
disp(['errcorr = ',num2str(errcorr)])
%% spectrum
filterDMD = TT<60;
indfilterDMD = find(filterDMD==1);
hf=figure(9876);
if(~isempty(indfilterDMD))
    stem(TT(indfilterDMD),coe(indfilterDMD).^2,'LineWidth',16);hold on;
end
filterDMD = TT>=60;
indfilterDMD = find(filterDMD==1);
stem(TT(indfilterDMD),coe(indfilterDMD).^2,'LineWidth',16);hold off;
set(gca,'FontSize',160);
set(gca,'TickLabelInterpreter','latex')
hf.Children.XLim = [0,80];
hf.Children.XTick = [0:20:80];
hf.Children.YTick = [0:50:250];
% hf.Children.YLabel.String = '$\alpha_i^2$';
% hf.Children.XLabel.String = '$t$';
hf.Children.XLabel.Interpreter = 'latex';
hf.Children.YLabel.Interpreter = 'latex';
hf.Children.YLim = [0,1.05*max(coe.^2)];
grid on;

% h = legend(['$0\%-1.5\%$'],['$1.5\%-7.5\%$'],['$7.5\%-20\%$'],['$20\%-100\%$']);
% h.Interpreter = 'Latex';
write_pdf_New('specEFNoise_DMD',hf,3000,2000)

%% display eigenvectors

% [~,numEV]=size(phi);
% for iii=1:1:min(numEV,16)
%     h=figure(1000+iii);imshow(reshape(phi(:,iii),row,col),[])
%     h.InnerPosition(3)=col;
%     drawnow;
%     ha = gca;
%     h.InnerPosition(4)=floor(h.InnerPosition(3)*row/col);
%     set(ha,'position',[0 0 1 1]); %[left bottom width height]
%     h = gcf;
%     set(h,'color','w');
%     write_pdf_New_Image(num2str(1000+iii),h,h.InnerPosition(3),h.InnerPosition(4))
% end
return

%%
% h3=figure(81);imshow(reshape(fkova,row,col),[]);%h3.Children.Colormap = jet;
% set(gca,'Xtick',[80]);
% set(gca,'Ytick',[80]);
% h3.InnerPosition(3)=col*4;%hh=colorbar;hh.FontSize = 40;
% drawnow;
% h3.InnerPosition(4)=row*4;%floor(h.InnerPosition(3));
% ha = gca;
% set(ha,'position',[0 0 1 1]); %[left bottom width height]
% % write_pdf_New('filteredEF',h3,1024,1024)
% h4=figure(82);imshow(reshape(fkova-f(:),row,col),[]);%h4.Children.Colormap = jet;
% set(gca,'Xtick',[80]);
% set(gca,'Ytick',[80]);
% h4.InnerPosition(3)=col*4;%hh=colorbar;hh.FontSize = 40;
% drawnow;
% h4.InnerPosition(4)=row*4;%floor(h.InnerPosition(3));
% ha = gca;
% set(ha,'position',[0 0 1 1]); %[left bottom width height]
% norm(fini(:)-fkova)
% h5 = figure(83);imshow(fini,[]);%h2.Children.Colormap = jet;
% set(gca,'Xtick',[80]);
% set(gca,'Ytick',[80]);
% h5.InnerPosition(3)=col*4;%hh=colorbar;hh.FontSize = 40;
% drawnow;
% h5.InnerPosition(4)=row*4;%floor(h.InnerPosition(3));
% ha = gca;
% set(ha,'position',[0 0 1 1]); %[left bottom width height]
% % write_pdf_New('filteredNoise',h4,1024,1024)
% % filteringError = norm(fkova(:)-eigenFun2DNewmann_1(:))^2
% return;


%
%
% figure(100);imagesc(reshape(fkova,row,col));colorbar;title('sh')
% figure(101);imagesc(fres);colorbar;title('re')
% figure(102);imshow(fres,[]);title('re')
%
%
%
% newMu = diag(phi'*A*phi)./diag(phi'*phi);
% newMu = real(newMu);
% lambdaTilde = 0;
% Lam = 0;
% for iii=1:1:r
%     phiRe = real(reshape(phi(:,iii),row,col));
%     pLapPhi = lapi(phiRe,p);
%     lambdaTilde(iii) = norm(pLapPhi(:))^2/(pLapPhi(:)'*phiRe(:));
%     Lam(iii) = (1-newMu(iii))*lambdaTilde(iii)/delta;
% end
% lambdaTilde
%
% T =1/(p-2)./real(Lam)
% [sortT,indT] = sort(T);
% ampli = abs(diag(phi'*phi));
% figure(300);h=stem(sortT,ampli(indT),'LineWidth',8);hold on;
% h.Parent.FontSize = 30;
% %%
% % test = randn(8);
% % coe = transpose(V)*fr;
% %tPoints = 1.2300    6.1500   16.4000   82.0000;
% maxT = 4.2;
% tPoints = [0.015 0.075 0.2 1]*maxT;
% coeTemp = zeros(size(coe));
% coeTemp(find(T<tPoints(1))) = coe(find(T<tPoints(1)));
% fkova1 = Uxr*V*coeTemp;
% % fkova10 = Uxr*[fr(1:2)',0,0,0,0,0,0]';
% figure(201);subplot(1,4,1);imshow(real(reshape(fkova1,row,col)),[])
%
% coeTemp = zeros(size(coe));
% coeTemp(find(T>=tPoints(1)&T<tPoints(2))) = coe(find(T>=tPoints(1)&T<tPoints(2)));
% fkova2 = Uxr*V*coeTemp;
% subplot(1,4,2);imshow(real(reshape(fkova2,row,col)),[])
%
% coeTemp = zeros(size(coe));
% coeTemp(find(T>=tPoints(2)&T<tPoints(3))) = coe(find(T>=tPoints(2)&T<tPoints(3)));
% fkova3 = Uxr*V*coeTemp;
% subplot(1,4,3);imshow(real(reshape(fkova3,row,col)),[])
%
% coeTemp = zeros(size(coe));
% coeTemp(find(T>=tPoints(3))) = coe(find(T>=tPoints(3)));
% fkova4 = Uxr*V*coeTemp;
% subplot(1,4,4);imshow(real(reshape(fkova4,row,col)),[])
% figure(205);imshow(real(reshape(fkova1+fkova2+fkova3+fkova4,row,col)),[])
% %% display images
% fkovaT = [fkova1,fkova2,fkova3,fkova4];
% for iii=1:1:4
%     h=figure(210+iii);imshow(real(reshape(fkovaT(:,iii),row,col)),[])
%     h.InnerPosition(3)=col;
%     drawnow;
%     ha = gca;
%     h.InnerPosition(4)=floor(h.InnerPosition(3)*row/col);
%     set(ha,'position',[0 0 1 1]); %[left bottom width height]
%     h = gcf;
%     set(h,'color','w');
% end
%
% %% How much phi are e.f. of p-Laplacian
% for iii=1:1:r
%     phir = real(phi(:,iii));
%     phiRre = reshape(phir,row,col);
%     ut = lapi(phiRre,p);
%     angle(iii) = ut(:)'*phiRre(:)/norm(phiRre(:))/norm(ut(:));
% end
% figure(400);hist(acos(angle)*180/pi)
%
%
% % PHI = Uxr*V;
% figure(500)
% for iii=1:1:r
%     subplot(r/4,4,iii);imshow(real(reshape(phi(:,iii),row,col)),[]);title(num2str(T(iii)))
% end