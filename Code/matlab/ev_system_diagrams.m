function [h1, h2] = ev_system_diagrams()
%EV_SYSTEM_DIAGRAMS  Schematic figures for the EV charging review.
%
%   [H1,H2] = EV_SYSTEM_DIAGRAMS() draws the two system schematics used in
%   the standards section of the review:
%
%     H1  EV charging system architecture: generation, transmission and
%         distribution, the charging station with its local renewable and
%         storage resources, and the management and communication layer.
%     H2  G2V and V2G bidirectional power-flow diagram, showing the power
%         electronic stages and the direction of energy and information flow.
%
%   Both are drawn in base MATLAB with rectangles, lines and text, so no
%   external drawing tool is required and the figures regenerate with the rest
%   of the analysis.  Verified for MATLAB R2018a.
%
%   Author : Turki G. Alghamdi, Jouf University.

cGen  = [0.86 0.92 0.86];
cGrid = [0.88 0.91 0.97];
cSta  = [0.99 0.94 0.86];
cVeh  = [0.94 0.90 0.96];
cCtl  = [0.93 0.93 0.93];
cEdge = [0.20 0.20 0.20];
cPow  = [0.00 0.4470 0.7410];
cInfo = [0.8500 0.3250 0.0980];

% ======================================================================== %
%  FIGURE 1 -- EV charging system architecture
% ======================================================================== %
h1 = figure('Color','w','Units','centimeters','Position',[1 1 19 10.6], ...
            'PaperPositionMode','auto');
ax = axes('Parent',h1,'Position',[0.01 0.02 0.98 0.94]);
hold(ax,'on'); axis(ax,'off'); set(ax,'XLim',[0 100],'YLim',[0 100]);

    function box_(x,y,w,ht,txt,col,fs,bold)
        rectangle('Parent',ax,'Position',[x y w ht],'Curvature',0.10, ...
                  'FaceColor',col,'EdgeColor',cEdge,'LineWidth',0.8);
        fw='normal'; if bold, fw='bold'; end
        text(ax,x+w/2,y+ht/2,txt,'HorizontalAlignment','center', ...
             'VerticalAlignment','middle','FontSize',fs,'FontWeight',fw, ...
             'FontName','Helvetica','Interpreter','none');
    end
    function arrow_(x1,y1,x2,y2,col,sty,lw)
        plot(ax,[x1 x2],[y1 y2],sty,'Color',col,'LineWidth',lw);
        d=[x2-x1,y2-y1]; d=d/max(eps,norm(d)); p=[-d(2) d(1)];
        b=[x2 y2]-1.9*d;
        patch('Parent',ax,'XData',[x2,b(1)+0.85*p(1),b(1)-0.85*p(1)], ...
              'YData',[y2,b(2)+0.85*p(2),b(2)-0.85*p(2)], ...
              'FaceColor',col,'EdgeColor',col);
    end
    function biarrow_(x1,y1,x2,y2,col,lw)
        arrow_(x1,y1,x2,y2,col,'-',lw); arrow_(x2,y2,x1,y1,col,'-',lw);
    end

box_( 2,68,19,13,sprintf('Conventional\ngeneration'),cGen,8.5,false);
box_( 2,49,19,13,sprintf('Renewable energy\nsources (PV, wind)'),cGen,8.5,false);
box_( 2,30,19,13,sprintf('Centralized energy\nstorage system'),cGen,8.5,false);
box_(28,49,17,32,sprintf('Transmission\nand\ndistribution\nnetwork\n\n(smart grid /\nmicrogrid)'),cGrid,8.5,false);
box_(52,63,20,18,sprintf('EV charging station\n\nAC Level 1 / Level 2\nDC fast / megawatt\nbattery swapping'),cSta,8.5,true);
box_(52,44,20,13,sprintf('On-site PV and\nlocal storage'),cSta,8.5,false);
box_(79,63,19,18,sprintf('Electric vehicles\n\nBEV / PHEV\nlight and heavy duty'),cVeh,8.5,true);
box_(79,44,19,13,sprintf('Driver preferences\narrival, dwell, SoC'),cVeh,8.5,false);
box_(28,10,70,20,sprintf(['Management and communication layer\n\n' ...
    'IEC 61851  |  ISO 15118 (Plug and Charge)  |  DIN SPEC 70121  |  ' ...
    'OCPP  |  IEC 63110\n' ...
    'centralized, decentralized and hybrid control  |  aggregation  |  ' ...
    'pricing and demand response  |  TLS and PKI security']),cCtl,8.5,true);

arrow_(21,74.5,28,72,cPow,'-',1.5);
arrow_(21,55.5,28,62,cPow,'-',1.5);
biarrow_(21,36.5,28,52,cPow,1.5);
biarrow_(45,68,52,70,cPow,1.8);
biarrow_(72,72,79,72,cPow,1.8);
arrow_(62,57,62,63,cPow,'-',1.5);
plot(ax,[88.5 88.5],[57 63],'-','Color',cEdge,'LineWidth',0.8);
arrow_(45,60,45,30.6,cInfo,'--',1.1);
arrow_(62,63,62,30.6,cInfo,'--',1.1);
arrow_(88.5,44,88.5,30.6,cInfo,'--',1.1);

text(ax,50,95,'Electric vehicle charging system architecture', ...
     'HorizontalAlignment','center','FontSize',11,'FontWeight','bold', ...
     'FontName','Helvetica');
text(ax, 2,88,'Power flow','FontSize',8.5,'Color',cPow,'FontWeight','bold', ...
     'FontName','Helvetica');
plot(ax,[15 22],[88 88],'-','Color',cPow,'LineWidth',1.8);
text(ax,27,88,'Information flow','FontSize',8.5,'Color',cInfo, ...
     'FontWeight','bold','FontName','Helvetica');
plot(ax,[48 55],[88 88],'--','Color',cInfo,'LineWidth',1.3);
hold(ax,'off');

% ======================================================================== %
%  FIGURE 2 -- G2V and V2G bidirectional power flow
% ======================================================================== %
h2 = figure('Color','w','Units','centimeters','Position',[1 1 19 9.8], ...
            'PaperPositionMode','auto');
bx = axes('Parent',h2,'Position',[0.01 0.02 0.98 0.94]);
hold(bx,'on'); axis(bx,'off'); set(bx,'XLim',[0 100],'YLim',[0 100]);

    function bbox_(x,y,w,ht,txt,col,fs,bold)
        rectangle('Parent',bx,'Position',[x y w ht],'Curvature',0.10, ...
                  'FaceColor',col,'EdgeColor',cEdge,'LineWidth',0.8);
        fw='normal'; if bold, fw='bold'; end
        text(bx,x+w/2,y+ht/2,txt,'HorizontalAlignment','center', ...
             'VerticalAlignment','middle','FontSize',fs,'FontWeight',fw, ...
             'FontName','Helvetica','Interpreter','none');
    end
    function barrow_(x1,y1,x2,y2,col,sty,lw)
        plot(bx,[x1 x2],[y1 y2],sty,'Color',col,'LineWidth',lw);
        d=[x2-x1,y2-y1]; d=d/max(eps,norm(d)); p=[-d(2) d(1)];
        b=[x2 y2]-2.0*d;
        patch('Parent',bx,'XData',[x2,b(1)+0.9*p(1),b(1)-0.9*p(1)], ...
              'YData',[y2,b(2)+0.9*p(2),b(2)-0.9*p(2)], ...
              'FaceColor',col,'EdgeColor',col);
    end

bbox_( 2,46,15,20,sprintf('AC grid\n\n50 / 60 Hz\npoint of\ncommon\ncoupling'),cGrid,8.5,true);
bbox_(21,46,17,20,sprintf('Bidirectional\nAC--DC\nconverter\n\n(PFC rectifier /\ngrid-tied inverter)'),cSta,8.2,false);
bbox_(42,46,17,20,sprintf('DC link\n\nfilter and\nprotection\n\nlocal storage tap'),cSta,8.2,false);
bbox_(63,46,17,20,sprintf('Bidirectional\nDC--DC\nconverter\n\n(isolated,\nbuck--boost)'),cSta,8.2,false);
bbox_(84,46,14,20,sprintf('EV battery\n\nBMS\nSoC, SoH\nthermal'),cVeh,8.5,true);

barrow_(17,60,21,60,cPow,'-',2.2);
barrow_(38,60,42,60,cPow,'-',2.2);
barrow_(59,60,63,60,cPow,'-',2.2);
barrow_(80,60,84,60,cPow,'-',2.2);
text(bx,50,70.5,'G2V: grid to vehicle (charging)','HorizontalAlignment','center', ...
     'FontSize',9.5,'FontWeight','bold','Color',cPow,'FontName','Helvetica');

barrow_(84,52,80,52,cInfo,'-',2.2);
barrow_(63,52,59,52,cInfo,'-',2.2);
barrow_(42,52,38,52,cInfo,'-',2.2);
barrow_(21,52,17,52,cInfo,'-',2.2);
text(bx,50,39.5,'V2G: vehicle to grid (discharging, ancillary services)', ...
     'HorizontalAlignment','center','FontSize',9.5,'FontWeight','bold', ...
     'Color',cInfo,'FontName','Helvetica');

bbox_( 2,7,44,24,sprintf(['G2V services\n\n' ...
    'valley filling and load shifting\n' ...
    'renewable absorption at low demand\n' ...
    'tariff-driven scheduling\n' ...
    'pooled peak-load reduction 21.0%% (95%% CI 14.1--27.9)']),cCtl,8.2,false);
bbox_(54,7,44,24,sprintf(['V2G services\n\n' ...
    'peak shaving and frequency regulation\n' ...
    'reserve and voltage support\n' ...
    'backup supply (V2H, V2B)\n' ...
    'pooled additional capacity fade +7.8 pp / 10 yr']),cCtl,8.2,false);

barrow_(24,46,24,31,cPow,'--',1.0);
barrow_(76,46,76,31,cInfo,'--',1.0);

text(bx,50,92,'G2V and V2G bidirectional power flow', ...
     'HorizontalAlignment','center','FontSize',11,'FontWeight','bold', ...
     'FontName','Helvetica');
text(bx,50,84,['Both directions traverse the same two power-electronic ' ...
     'stages; the control layer selects the mode.'], ...
     'HorizontalAlignment','center','FontSize',8.5,'FontAngle','italic', ...
     'FontName','Helvetica');
hold(bx,'off');
end
