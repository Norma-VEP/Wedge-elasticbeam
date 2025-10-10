% elastic beam
beam_load = (beam_y-surface_y-(beam_init-surface_init))*gravity_y*RockDensity;
aaa=1e6;
bbb=1e-9;
num1B=1;
if BeamBC_left == -1
    iiB(num1B)   =   1;
    jjB(num1B)   =   1;
    ssB(num1B)   =   aaa*1;
    iiB(num1B+1) =   1;
    jjB(num1B+1) =   2;
    ssB(num1B+1) =   aaa*-2;
    iiB(num1B+2) =   1;
    jjB(num1B+2) =   3;
    ssB(num1B+2) =   aaa*1;
    iiB(num1B+3) =   2;
    jjB(num1B+3) =   2;
    ssB(num1B+3) =   aaa*1;
    iiB(num1B+4) =   2;
    jjB(num1B+4) =   3;
    ssB(num1B+4) =   aaa*-2;
    iiB(num1B+5) =   2;
    jjB(num1B+5) =   4;
    ssB(num1B+5) =   aaa*1;
    RB(num1B)    =   0;
    RB(num1B+1)  =   0;
    num1B=7;
else
    iiB(num1B)   =   1;
    jjB(num1B)   =   1;
    ssB(num1B)   =   aaa*1;
    iiB(num1B+1) =   2;
    jjB(num1B+1) =   2;
    ssB(num1B+1) =   aaa*1;
    RB(num1B)    =   aaa*BeamBC_left;
    RB(num1B+1)  =   aaa*BeamBC_left;
    num1B=3;
end

if BeamBC_right == -1
    iiB(num1B)   =   (nx-1)*beam_nodes+1;
    jjB(num1B)   =   (nx-1)*beam_nodes+1;
    ssB(num1B)   =   aaa*1;
    iiB(num1B+1) =   (nx-1)*beam_nodes+1;
    jjB(num1B+1) =   (nx-1)*beam_nodes+1-1;
    ssB(num1B+1) =   aaa*-1;
    iiB(num1B+2) =   (nx-1)*beam_nodes;
    jjB(num1B+2) =   (nx-1)*beam_nodes;
    ssB(num1B+2) =   aaa*1;
    iiB(num1B+3) =   (nx-1)*beam_nodes;
    jjB(num1B+3) =   (nx-1)*beam_nodes-1;
    ssB(num1B+3) =   aaa*-1;
    RB((nx-1)*beam_nodes+1)     =   0;
    RB((nx-1)*beam_nodes)       =   0;
    num1B=num1B+4;
else
    iiB(num1B)   =   (nx-1)*beam_nodes+1;
    jjB(num1B)   =   (nx-1)*beam_nodes+1;
    ssB(num1B)   =   aaa*1;
    iiB(num1B+1) =   (nx-1)*beam_nodes;
    jjB(num1B+1) =   (nx-1)*beam_nodes;
    ssB(num1B+1) =   aaa*1;
    RB((nx-1)*beam_nodes+1)     =   aaa*BeamBC_right;
    RB((nx-1)*beam_nodes)       =   aaa*BeamBC_right;
    num1B=num1B+2;
end

num2B = ((nx-1)*beam_nodes+1-5)+num1B;

iiB(num1B:num2B) = 3:(nx-1)*beam_nodes+1-2;
jjB(num1B:num2B) = 3:(nx-1)*beam_nodes+1-2;
ssB(num1B:num2B) = bbb*(6*BeamCoeff/(dx/beam_nodes)^4+3300*gravity_y);

num1B = num2B+1; num2B = ((nx-1)*beam_nodes+1-5)+num1B;

iiB(num1B:num2B) = 3:(nx-1)*beam_nodes+1-2;
jjB(num1B:num2B) = 4:(nx-1)*beam_nodes+1-1;
ssB(num1B:num2B) = bbb*-4*BeamCoeff/(dx/beam_nodes)^4;

num1B = num2B+1; num2B = ((nx-1)*beam_nodes+1-5)+num1B;

iiB(num1B:num2B) = 3:(nx-1)*beam_nodes+1-2;
jjB(num1B:num2B) = 2:(nx-1)*beam_nodes+1-3;
ssB(num1B:num2B) = bbb*-4*BeamCoeff/(dx/beam_nodes)^4;

num1B = num2B+1; num2B = ((nx-1)*beam_nodes+1-5)+num1B;

iiB(num1B:num2B) = 3:(nx-1)*beam_nodes+1-2;
jjB(num1B:num2B) = 5:(nx-1)*beam_nodes+1;
ssB(num1B:num2B) = bbb*BeamCoeff/(dx/beam_nodes)^4;

num1B = num2B+1; num2B = ((nx-1)*beam_nodes+1-5)+num1B;

iiB(num1B:num2B) = 3:(nx-1)*beam_nodes+1-2;
jjB(num1B:num2B) = 1:(nx-1)*beam_nodes+1-4;
ssB(num1B:num2B) = bbb*BeamCoeff/(dx/beam_nodes)^4;

RB(3:(nx-1)*beam_nodes+1-2,1) =  bbb*beam_load(3:(nx-1)*beam_nodes+1-2);

LB = sparse(iiB,jjB,ssB,(nx-1)*beam_nodes+1,(nx-1)*beam_nodes+1);

beam_y_new(1,:) = LB\RB+beam_init;

% ==========================================================

y_shift=beam_y_new-beam_y;

nj  =   fix(xm/(dx/surface_nodes))+1;
mid =   (xm-surface_x(nj))/(dx/surface_nodes);

mym1 =   surface_y(nj)-mid.*(surface_y(nj)-surface_y(nj+1));
mym2 =   beam_y(nj)-mid.*(beam_y(nj)-beam_y(nj+1));
mym3 =   y_shift(nj)-mid.*(y_shift(nj)-y_shift(nj+1));

ind1=find(ym<mym1);
ind2=find(ym>mym2);
ind3=find(ym>mym1&ym<mym2);

ym(ind1) = ym(ind1) + mym3(ind1).*(ym(ind1)./mym1(ind1));
ym(ind2) = ym(ind2) + mym3(ind2).*(1-((ym(ind2)-mym2(ind2))./(Ly-mym2(ind2))));
ym(ind3) = ym(ind3) + mym3(ind3);

% ind=ym>Ly;
% ym(ind)=Ly;

beam_y=y_shift+beam_y;
surface_y=surface_y+y_shift;

clear mym1 mym2 mym3 ssB jjB iiB;

div_beam(2:(nx))	= (beam_y(1:beam_nodes:end-beam_nodes+1)-beam_y(beam_nodes:beam_nodes:end));
div_beam(1)         = div_beam(2);
div_beam(nx+1)   	= div_beam(nx);
angle               = atand(div_beam/(dx));

vx_beam = cosd(angle);
vy_beam = sind(angle);

vx_beam_x = (vx_beam(2:end)+vx_beam(1:end-1))./2;

ind = max(find(beam_y(1)-y_Vx>=0));

BC_left_init     = -0.01*[zeros(1,ind-2) 0.5 ones(1,ny-ind+2)].*vx_beam(1);  % IN TOTAL HAVE TO BE ny+1 ENTRIES
BC_right_init    = -0.010;
BC_top_init      = -0.010*y_Vx(ind-1)/Lx*vx_beam(1)+0.01*sum(vy_beam)/length(vy_beam);
BC_bottom_init   = -0.01*vx_beam_x(2:end-1);
bound            = {'freeslip','noslip','velocity','external','mixed'};
top_BC           = bound(1);
bottom_BC        = bound(3);
left_BC          = bound(5);
right_BC         = bound(1);
left_mix                = 1;
left_mix_R(1:ind)       = 0;
left_mix_R(ind+1:ny-2)  = 0.01*vy_beam(1);
bottom_mix          = [0.01*vy_beam 0.01*vy_beam];

