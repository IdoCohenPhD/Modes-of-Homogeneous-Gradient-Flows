%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% p-Flow.
%% decay profile


close all;
clear all;
clc;
addpath('./pLaplace')



load './eigenpairs/eigenFun2DNewmann_1_5.mat'
f = eigenFun2DNewmann_1;
p=1.5;
Delta_pf = lapi(f,p);
Ru = -Delta_pf(:)'*f(:)/norm(f(:))^2;
T=[0:0.001:74.298];
h=figure();movegui('northwest');
plot(T,(Ru*(2-p)*T - 1).^(1/(2-p)));hold off;
for iii=1:1:length(h.Children.Children)
    h.Children.Children(iii).LineWidth = 8;
end
grid on;
h.Children.FontSize = 140;
h.Children.TickLabelInterpreter = 'Latex';
h.Children.YLim = [0,1.05];
dd = xlabel('$t$','Position',[75,0]);
h.Children.XLabel.Interpreter = 'latex';
h.Children.YLabel.String = '$a(t)$';
h.Children.YLabel.Interpreter = 'latex';
% h.Children.YLim = [0,10*max(spec1)];
% h.Children.YScale = 'log';
h.Children.XLim = [T(1) T(end)+1];
Text = 1/(2-p)/Ru;
h.Children.XTick = [T(1):ceil((Text+10)/5):Text+10];
% h.Children.YTick = 10.^[0:ceil((log(max(spec1)))/5):log(max(spec1))+1];
% h.Children.XTick = [0:ceil(4.2/5):4.2];
pause(0.00001);
% frame_h = get(handle(gcf),'JavaFrame');
% set(frame_h,'Maximized',1);
% drawnow
% ax_s=gca; outerpos = ax_s.OuterPosition;
% ti = ax_s.TightInset;
% left = outerpos(1) + ti(1);
% bottom = outerpos(2) + ti(2);
% ax_width = outerpos(3) - ti(1) - ti(3);
% ax_height = outerpos(4) - ti(2) - ti(4);
% ax_s.Position = [left bottom ax_width ax_height];
write_pdf_New_Image('decayD2',h,2000,1275)
return

% h=figure(86);plot([0:1:length(eigenFun)-1],eigenFun);
h=figure(86);surf(f);
% for iii=1:1:length(h.Children.Children)
%     h.Children.Children(iii).LineWidth = 8;
% end
grid on;
h.Children.FontSize = 70;
h.Children.TickLabelInterpreter = 'Latex';
h.Children.ZLim = [1.05*min(f(:)),1.05*max(f(:))];
% h.Children.YLim = [0,10*max(spec1)];
% h.Children.YScale = 'log';
% h.Children.XLim = [0 length(eigenFun)-1];
% h.Children.XTick = [0:ceil((length(eigenFun)-1)/5):length(eigenFun)-1];
% h.Children.YTick = 10.^[0:ceil((log(max(spec1)))/5):log(max(spec1))+1];
% h.Children.XTick = [0:ceil(4.2/5):4.2];
pause(0.00001);
frame_h = get(handle(gcf),'JavaFrame');
set(frame_h,'Maximized',1);
drawnow
ax_s=gca; outerpos = ax_s.OuterPosition;
ti = ax_s.TightInset;
left = outerpos(1) + ti(1);
bottom = outerpos(2) + ti(2);
ax_width = outerpos(3) - ti(1) - ti(3);
ax_height = outerpos(4) - ti(2) - ti(4);
ax_s.Position = [left bottom ax_width ax_height];
% h = legend(['$0\%-1.5\%$'],['$1.5\%-7.5\%$'],['$7.5\%-20\%$'],['$20\%-100\%$']);
% h.Interpreter = 'Latex';


u = f;

p = 1.5;

ite=0;
Delta_pu = lapi(u,p);
angleT = acos(sum(sum(Delta_pu.*u))/norm(Delta_pu(:))/norm(u(:)))*180/pi;
dt = (-Delta_pu(:)'*u(:)/norm(Delta_pu(:))^2)/100;
Ru = -Delta_pu(:)'*u(:)/norm(u(:))^2;
lambda = Ru;
F = [];
uOne = [];
dtT =  [];
T =  0;
Ru = [];
for iii=1:1:3*10^5
    ite = ite +1;
    uOne = [uOne,u(1)];
    Delta_pu = lapi(u,p);
    Ru = [Ru,Delta_pu(:)'*u(:)/norm(u(:))^2];
    ut = Delta_pu;
    lambdaMax = abs((mean(abs(u(:))))^(p-2));
    dt = 1/lambdaMax/100;
    
    dtT = [dtT,dt];
    angleT(ite) = sum(sum(Delta_pu.*u))/norm(Delta_pu(:))/norm(u(:));
    
    
    if(mod(ite,1e3)==1)
        figure(26)
        subplot(3,2,1);imagesc(u);colorbar;
        subplot(3,2,2);imagesc(ut);colorbar;
        subplot(6,1,6); plot(angleT);legend(num2str(angleT(end)))
        drawnow;
        if(makeMovie)
            h= figure(123);
            
            h = subplot(1,2,1);plot([0:100],u,'LineWidth',4);title('$u(x)$','Interpreter','latex','FontSize',60);
            grid on;
            h.FontSize = 60;
            h.Title.FontSize = 60;
            h.XLim=[0,100];
            h.YLim=[-1.2,1.2];
            %             h.Title.Position(2) = 1.2;
            if(lambdaTrue)
                h = subplot(2,2,2);plot(T,abs(Ru),'LineWidth',4);title('$|\lambda(t)|$','Interpreter','latex','FontSize',60);
                grid on;
                h.FontSize = 28;
                h.Title.FontSize = 50;
                h.XLim=[0,340];
                h.YLim=[0,0.1];
                h.Position(4) = 0.305;
                h.Title.Position(2) = 0.0975;
                h = subplot(2,2,4);plot(dtT,'LineWidth',4);title('$dt\propto |\lambda(t)|^{-1}$','Interpreter','latex','FontSize',60);
                grid on;
                h.FontSize = 28;
                h.Title.FontSize = 50;
                h.XLim=[0,1.1*10^5+1];
                h.YLim=[0,0.0082];
                h.Position(4) = 0.305;
                h.Title.Position(2) = max(dtT)+2.125e-4;
            else
                h = subplot(1,2,2);plot(T,uOne,'LineWidth',4);title('$a(t)$','Interpreter','latex','FontSize',60);
                grid on;
                h.FontSize = 60;
                h.Title.FontSize = 60;
                h.XLim=[0,340];
                h.YLim=[0,1];
            end
            drawnow;
            F = [F,getframe(gcf)];
        end
    end
    u = u + ut*dt;
    T = [T,T(end)+dt];
end

%%
h = figure();
% plot(T(1:1:end-1),uOne);hold on;
plot(T,(lambda*(2-p)*T - 1).^(1/(2-p)),'--');hold off;
for iii=1:1:length(h.Children.Children)
    h.Children.Children(iii).LineWidth = 8;
end
grid on;
h.Children.FontSize = 70;
h.Children.TickLabelInterpreter = 'Latex';
h.Children.YLim = [0,1.05*max(uOne)];
h.Children.XLabel.String = '$t$';
h.Children.XLabel.Interpreter = 'latex';
h.Children.YLabel.String = '$u(0,0)$';
h.Children.YLabel.Interpreter = 'latex';
% h.Children.YLim = [0,10*max(spec1)];
% h.Children.YScale = 'log';
h.Children.XLim = [T(1) T(end)+1];
Text = 1/(2-p)/lambda;
h.Children.XTick = [T(1):ceil((Text+10)/5):Text+10];
% h.Children.YTick = 10.^[0:ceil((log(max(spec1)))/5):log(max(spec1))+1];
% h.Children.XTick = [0:ceil(4.2/5):4.2];
pause(0.00001);
frame_h = get(handle(gcf),'JavaFrame');
set(frame_h,'Maximized',1);
drawnow
ax_s=gca; outerpos = ax_s.OuterPosition;
ti = ax_s.TightInset;
left = outerpos(1) + ti(1);
bottom = outerpos(2) + ti(2);
ax_width = outerpos(3) - ti(1) - ti(3);
ax_height = outerpos(4) - ti(2) - ti(4);
ax_s.Position = [left bottom ax_width ax_height];
h = legend(['Experimental Result'],['Analytic Result']);
h.Interpreter = 'Latex';
%%
if(makeMovie)
    if(lambdaTrue)
    writerObj = VideoWriter('decayProfileLambda.avi');
    else
        writerObj = VideoWriter('decayProfile.avi');
    end
    writerObj.FrameRate = 6;
    % set the seconds per image
    % open the video writer
    open(writerObj);
    % write the frames to the video
    for iii=1:1:length(F)
        % convert the image to a frame
        frame = F(iii);
        writeVideo(writerObj, frame);
    end
    
%         for iii=9:-1:1
%             % convert the image to a frame
%             frame = F(end);
%             writeVideo(writerObj, frame);
%         end
    %
    % close the writer object
    close(writerObj);
end