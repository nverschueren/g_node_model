function [bx,by] = gnode_polygon(gp)
% gnode_polygon: boundary of a G-node (source - neck - tail), in micrometres.
%
%  [bx,by] = gnode_polygon(gp)
%  gp.H      width of source and tail (um)
%  gp.Ls     source length (um)
%  gp.Ln     neck (node) length (um); 0 -> plain rectangle (w/o node control)
%  gp.wn     neck width (um)
%  gp.Lt     tail length (um)
%  gp.r_out  fillet radius at the 4 outer corners (um, 0 = sharp)
%  gp.r_neck fillet radius at the 8 neck corners (um, 0 = sharp)
%
% x runs along the pattern (source at x=0), y across it (centred at 0).
% Output is counter-clockwise and open (last point not repeated).
% Fillets are sampled every <=5 deg so that boundarypdeo.m (corner = turn
% >15 deg) treats a rounded corner as smooth, and a sharp one as a corner.

H=gp.H; Ls=gp.Ls; Ln=gp.Ln; wn=gp.wn; Lt=gp.Lt; L=Ls+Ln+Lt;
if Ln==0                                            % rectangle, no node
    P = [0 -H/2; L -H/2; L H/2; 0 H/2];
    R = gp.r_out*[1 1 1 1];
else
    a=Ls; b=Ls+Ln;
    P = [0 -H/2; a -H/2; a -wn/2; b -wn/2; b -H/2; L -H/2; ...
         L  H/2; b  H/2; b  wn/2; a  wn/2; a  H/2; 0  H/2];
    R = [gp.r_out gp.r_neck gp.r_neck gp.r_neck gp.r_neck gp.r_out ...
         gp.r_out gp.r_neck gp.r_neck gp.r_neck gp.r_neck gp.r_out];
end

n=size(P,1); bx=[]; by=[];
for i=1:n
    A=P(mod(i-2,n)+1,:); V=P(i,:); B=P(mod(i,n)+1,:);
    r=R(i);
    if r<=0
        bx(end+1)=V(1); by(end+1)=V(2); %#ok<AGROW>
        continue
    end
    u1=(A-V)/norm(A-V); u2=(B-V)/norm(B-V);
    th=acos(max(-1,min(1,dot(u1,u2))))/2;          % half the interior angle
    t=r/tan(th);
    t=min(t, 0.5*min(norm(A-V),norm(B-V)));         % fillet must fit on both edges
    r=t*tan(th);
    T1=V+u1*t; T2=V+u2*t;
    bis=(u1+u2)/norm(u1+u2); C=V+bis*r/sin(th);
    a1=atan2(T1(2)-C(2),T1(1)-C(1)); a2=atan2(T2(2)-C(2),T2(1)-C(1));
    da=mod(a2-a1+pi,2*pi)-pi;                       % shorter way round (< pi)
    na=max(2,ceil(abs(da)/(5*pi/180)));
    s=a1+da*(0:na)/na;
    bx=[bx, C(1)+r*cos(s)]; by=[by, C(2)+r*sin(s)]; %#ok<AGROW>
end
bx=bx(:); by=by(:);
keep=[true; hypot(diff(bx),diff(by))>1e-9];         % drop duplicate points
bx=bx(keep); by=by(keep);
if hypot(bx(end)-bx(1),by(end)-by(1))<1e-9; bx(end)=[]; by(end)=[]; end
end
