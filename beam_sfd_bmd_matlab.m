function R = beam_sfd_bmd_matlab(L,E_GPa,I_mm4,supports,loads,nPerSegment)
% BEAM_SFD_BMD_MATLAB  Euler-Bernoulli beam FEM + section-cut SFD/BMD.
% Units: L [m], E [GPa], I [mm^4], point loads [kN], distributed
% loads [kN/m], applied moments [kN.m]. Output reactions [kN, kN.m],
% shear [kN], moment [kN.m], deflection [m].
%
% supports: N-by-2 matrix [x, fixedRotation]. Every support restrains
% vertical translation; fixedRotation=1 also restrains rotation.
% loads: struct array with fields:
%   type = 'point'|'udl'|'uvl'|'moment'
%   magnitude = point load [kN], UDL [kN/m], clockwise couple [kN.m],
%               or UVL start intensity [kN/m]
%   x1 = point/couple position or distributed-load start [m]
%   x2 = distributed-load end [m] (UDL/UVL only)
%   magnitude2 = UVL end intensity [kN/m] (UVL only)
% Positive force magnitudes act downward. Positive applied moments are
% clockwise. Positive reported bending moment is sagging.
%
% Example:
%   L=6; E=200; I=8e6;
%   supports=[0 0; 6 0];
%   loads=struct('type','point','magnitude',20,'x1',3);
%   R=beam_sfd_bmd_matlab(L,E,I,supports,loads,12);
%
% This function is independent of the browser app and can be used to
% cross-check its numerical output. Requires base MATLAB only.

if nargin<6 || isempty(nPerSegment), nPerSegment=12; end
validateattributes(L,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(E_GPa,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(I_mm4,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(nPerSegment,{'numeric'},{'scalar','integer','>=',2});
if size(supports,2)~=2 || isempty(supports), error('supports must be N-by-2 [x,fixedRotation].'); end
if any(supports(:,1)<0 | supports(:,1)>L) || any(~ismember(supports(:,2),[0 1]))
    error('Support coordinates must lie on the beam; fixedRotation must be 0 or 1.');
end
if isempty(loads), loads=struct('type',{},'magnitude',{},'x1',{},'x2',{},'magnitude2',{}); end

key=[0;L;supports(:,1)];
for k=1:numel(loads)
    typ=lower(char(loads(k).type)); x1=loads(k).x1;
    if x1<0 || x1>L, error('Load %d start/position is outside the beam.',k); end
    key(end+1,1)=x1; %#ok<AGROW>
    if any(strcmp(typ,{'udl','uvl'}))
        x2=loads(k).x2;
        if x2<=x1 || x2>L, error('Distributed load %d must satisfy x1 < x2 <= L.',k); end
        key(end+1,1)=x2; %#ok<AGROW>
    elseif ~any(strcmp(typ,{'point','moment'}))
        error('Unsupported load type: %s',typ);
    end
end
key=unique(key); x=[];
for k=1:numel(key)-1
    x=[x; linspace(key(k),key(k+1),nPerSegment+1).']; %#ok<AGROW>
end
x=unique(x); nn=numel(x); nd=2*nn; EI=(E_GPa*1e9)*(I_mm4*1e-12);
K=zeros(nd); F=zeros(nd,1);
% Four-point Gauss integration for consistent distributed-load vectors.
gp=[-0.861136311594053,-0.339981043584856,0.339981043584856,0.861136311594053];
gw=[0.347854845137454,0.652145154862546,0.652145154862546,0.347854845137454];
for e=1:nn-1
    xa=x(e); xb=x(e+1); le=xb-xa;
    ke=EI/le^3*[12 6*le -12 6*le;6*le 4*le^2 -6*le 2*le^2;-12 -6*le 12 -6*le;6*le 2*le^2 -6*le 4*le^2];
    fe=zeros(4,1);
    for k=1:numel(loads)
        typ=lower(char(loads(k).type));
        if ~any(strcmp(typ,{'udl','uvl'})), continue; end
        a=max(xa,loads(k).x1); b=min(xb,loads(k).x2);
        if b<=a, continue; end
        for g=1:4
            xx=(a+b)/2+(b-a)/2*gp(g); xi=(xx-xa)/le;
            if strcmp(typ,'udl'), q=loads(k).magnitude;
            else, q=loads(k).magnitude+(loads(k).magnitude2-loads(k).magnitude)*(xx-loads(k).x1)/(loads(k).x2-loads(k).x1); end
            N=[1-3*xi^2+2*xi^3; le*(xi-2*xi^2+xi^3); 3*xi^2-2*xi^3; le*(-xi^2+xi^3)];
            % Upward displacement is positive; downward distributed load is negative.
            fe=fe-N*q*(b-a)/2*gw(g);
        end
    end
    dof=[2*e-1,2*e,2*e+1,2*e+2];
    K(dof,dof)=K(dof,dof)+ke; F(dof)=F(dof)+fe;
end
% Concentrated actions are applied at mesh nodes (all load positions are nodes).
for k=1:numel(loads)
    typ=lower(char(loads(k).type)); idx=find(abs(x-loads(k).x1)<1e-10,1);
    if strcmp(typ,'point'), F(2*idx-1)=F(2*idx-1)-loads(k).magnitude;
    elseif strcmp(typ,'moment'), F(2*idx)=F(2*idx)-loads(k).magnitude; end
end
fixed=[];
for k=1:size(supports,1)
    idx=find(abs(x-supports(k,1))<1e-10,1); fixed(end+1)=2*idx-1; %#ok<AGROW>
    if supports(k,2)==1, fixed(end+1)=2*idx; end %#ok<AGROW>
end
free=setdiff(1:nd,unique(fixed)); u=zeros(nd,1);
if isempty(free), error('No free degrees of freedom.'); end
if rcond(K(free,free))<1e-12, error('Unstable or singular beam model. Check supports.'); end
u(free)=K(free,free)\F(free); Reac=K*u-F;

% Recover V and M from equilibrium of the left-hand portion of the beam.
% Evaluate both sides of point-force/couple locations to retain diagram jumps.
plotX=unique([x; arrayfun(@(q)q.x1,loads(:))']);
for k=1:numel(loads)
    if any(strcmpi(loads(k).type,{'udl','uvl'})), plotX=[plotX;loads(k).x2]; end %#ok<AGROW>
end
plotX=unique(plotX); epsx=max(1e-8,L*1e-8); X=[]; V=[]; M=[];
for j=1:numel(plotX)
    xx=plotX(j);
    [vl,ml]=sectionAt(xx-epsx,Reac,x,supports,loads);
    [vr,mr]=sectionAt(xx+epsx,Reac,x,supports,loads);
    if j==1, X(end+1,1)=xx; V(end+1,1)=vr; M(end+1,1)=mr;
    else
        if abs(vr-vl)>1e-8 || abs(mr-ml)>1e-8
            X(end+1,1)=xx-epsx; V(end+1,1)=vl; M(end+1,1)=ml; %#ok<AGROW>
            X(end+1,1)=xx+epsx; V(end+1,1)=vr; M(end+1,1)=mr; %#ok<AGROW>
        else
            X(end+1,1)=xx; V(end+1,1)=vr; M(end+1,1)=mr; %#ok<AGROW>
        end
    end
end
% Dense smooth curves between discontinuities.
xd=linspace(0,L,max(401,20*nn)).'; Vd=zeros(size(xd)); Md=zeros(size(xd));
for j=1:numel(xd), [Vd(j),Md(j)]=sectionAt(xd(j),Reac,x,supports,loads); end
% Nodal reactions and displacement output.
reactionRows=[];
for k=1:size(supports,1)
    idx=find(abs(x-supports(k,1))<1e-10,1);
    reactionRows(end+1,:)=[supports(k,1),Reac(2*idx-1),Reac(2*idx)]; %#ok<AGROW>
end
R=struct('xNodes',x,'displacement_m',u(1:2:end),'rotation_rad',u(2:2:end), ...
    'reactions',[reactionRows(:,1),reactionRows(:,2),reactionRows(:,3)], ...
    'diagramX',X,'shearAtDiagramX',V,'momentAtDiagramX',M, ...
    'x',xd,'V',Vd,'M',Md,'maxAbsV',max(abs(Vd)),'maxAbsM',max(abs(Md)), ...
    'convention','Downward loads and clockwise couples positive; sagging BMD positive.');

figure('Name','Beam SFD and BMD','Color','w');
subplot(2,1,1); plot(X,V,'LineWidth',1.6); grid on; yline(0,'k-'); xlabel('x (m)'); ylabel('V (kN)'); title('Shear Force Diagram');
subplot(2,1,2); plot(X,M,'LineWidth',1.6); grid on; yline(0,'k-'); xlabel('x (m)'); ylabel('M (kN.m)'); title('Bending Moment Diagram');

    function [v,m]=sectionAt(cut,react,nodes,sups,ld)
        cut=max(0,min(L,cut)); v=0; m=0;
        for s=1:size(sups,1)
            if sups(s,1)<cut+1e-10
                ii=find(abs(nodes-sups(s,1))<1e-10,1);
                rv=react(2*ii-1); rm=react(2*ii);
                v=v+rv; m=m+rv*(cut-sups(s,1))-rm;
            end
        end
        for q=1:numel(ld)
            typ=lower(char(ld(q).type)); a=ld(q).x1;
            if strcmp(typ,'point') && a<cut+1e-10
                p=ld(q).magnitude; v=v-p; m=m-p*(cut-a);
            elseif strcmp(typ,'moment') && a<cut+1e-10
                m=m-ld(q).magnitude;
            elseif any(strcmp(typ,{'udl','uvl'}))
                b=min(cut,ld(q).x2); if b<=a, continue; end
                if strcmp(typ,'udl'), q0=ld(q).magnitude; q1=q0;
                else
                    q0=ld(q).magnitude;
                    q1=q0+(ld(q).magnitude2-q0)*(b-a)/(ld(q).x2-a);
                end
                w=(q0+q1)*(b-a)/2;
                if abs(q0+q1)<eps, arm=(b-a)/2;
                else, arm=(b-a)*(q0+2*q1)/(3*(q0+q1)); end
                v=v-w; m=m-w*(cut-(a+arm));
            end
        end
    end
end
