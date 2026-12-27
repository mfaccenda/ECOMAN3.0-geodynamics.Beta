%CitcomS_to_DREX_M.m
%
%Convert the CITCOMs output (GDA.h5: coordinates, GDA.NNNNN.h5: fields) in the
%input files of D-REX_M (vtpNNNNN.h5, saved in the current folder) with
%velocity (V1,V2,V3), temperature (Tk), pressure (Pr) and fraction of
%deformation accommodated by dislocation creep (Fd).
%
%Set the parameters in section A and the numbers of the files in section C
%
%Steps:
% A)  parameters
% B)  CITCOMs grid, PREM pressure and output grid
% C)  for each file: read the fields of each cap, convert the units and
%     compute Fd from the stress, the temperature and the grain size
% C1) gridmod = 1: save them as they are
% C2) gridmod = 2,3: interpolate them on the Yin-Yang grid
% D)  figures of one layer, to check the result
% E)  save the grid, the fields and the time
%
%Order of the nodes in the vtp files: the radial nodes vary fastest, then
%longitude and colatitude, and then the caps, or the Yin and Yang grids

close all
clear

%Angles are in radians in the CITCOMs files and in the vtp files, in degrees
%in drexm_input.dat
rad2deg=  180/pi;
deg2rad = pi/180;

[PREM] = prem;

%% A) INPUT

%Eulerian grid saved in the vtp files. No flag is needed in drexm_input.dat:
%D-REX_M recognizes the grid from the content of the first vtp file
%
% gridmod = 1: original CITCOMs grid (caps). The fields are not interpolated
% gridmod = 2: Yin-Yang grid, with the radial nodes of CITCOMs (variable spacing)
% gridmod = 3: Yin-Yang grid, with constant spacing along the 3 axes
gridmod = 1;

%Yin-Yang grid (not used when gridmod = 1): same as in drexm_input.dat
%To have same node distance along long. and colat:
% colatnum = (phinum - 3 ) / 3 + 3
phinum   = 272; %nodes along longitude, 600 for high resolution Paraview grids
colatnum = 92;  %nodes along colatitude

%Radial axis of the Yin-Yang grid (used only when gridmod = 3)
rnum = 113;
rmin = 3606e3;
rmax = 6371e3;

%Grain size of olivine (mm), used to compute Fd with the olivine flow laws
%Fd increases with the grain size: test 3 and 10 mm as extreme cases
grainsize = 5;

%Depth (km) of the layer to be plotted
depthplot = 0;

%Path to the CITCOMs files (with / at the end)
path = './';

% Scaling factors
sec2year = 365.25*86400;
earth_radius = 6371e3; % m
therm_diff = 1e-6; % m^2/s
eta_ref = 1.0e21; % Pa s
velocity_scale = therm_diff/earth_radius; % To m/s
stress_scale = therm_diff * eta_ref / earth_radius^2; % To Pa
t_conversion = earth_radius^2.0 / therm_diff;% To sec

if(gridmod ~= 1 && gridmod ~= 2 && gridmod ~= 3)
    error('gridmod must be 1, 2 or 3');
end

%% B) Read CITCOMs coordinate file and define the output grid
%coord(1:3,:,:,:,:) = colatitude, longitude (radians) and radius (between 0 and 1)
fname = [path, 'GDA.h5'];
coord = h5read(fname,'/coord');

[nx,nr,nlon,ncolat,ncaps]=size(coord);

nodenumA = nr*nlon*ncolat;

%CITCOMs radial nodes
rcit = double(squeeze(coord(3,:,1,1,1))) * earth_radius; rcit = rcit(:);

%PREM pressure (Pa) along the radial axis
%idx = first line of PREM deeper than the node. Linear interpolation with the
%line above it, and conversion from GPa to Pa
PrPREM = zeros(nr,1);
for i = 1 : nr
    idx = find((PREM(:,2)*1e3) < rcit(i),1);
    if idx <= 1
        PrPREM(i) = PREM(1,8);
    else
        d2 = (rcit(i) - PREM(idx,2)*1e3)/(PREM(idx-1,2)*1e3-PREM(idx,2)*1e3);
        PrPREM(i) = PREM(idx,8)*(1-d2) + PREM(idx-1,8)*d2;
    end
end
PrPREM = PrPREM*1e9;

if(gridmod == 1)

    %Original CITCOMs grid
    r = rcit;
    %Longitude and colatitude do not change along the radius: one value for each column
    colatcap = double(reshape(coord(1,1,:,:,:),nlon,ncolat,ncaps));
    loncap   = double(reshape(coord(2,1,:,:,:),nlon,ncolat,ncaps));

    fprintf(1,['\n Original CITCOMs grid: %d caps of %d x %d columns, %d radial nodes from %12.5em to %12.5em \n' ...
        ' The Eulerian grid in drexm_input.dat does not need to be changed: it is not used for the CITCOMs fields \n'],...
        ncaps,nlon,ncolat,nr,r(1),r(end));

else

    %YIN-YANG grids: same as in drexm_input.dat

    %Each of the two grids covers 270° along longitude and 90° along colatitude,
    %plus one node on each side, where the grids overlap
    %Axis 1: longitude
    dphi=270/(phinum-1-2);
    phi=-135-dphi:dphi:135+dphi;

    %Axis 2: radial distance
    if(gridmod == 2)
        r = rcit;
        rnum = nr;
    else
        r = linspace(rmin,rmax,rnum)';
    end

    %Axis 3: colatitude
    dcolat=90/(colatnum-1-2);
    colat=45-dcolat:dcolat:135+dcolat;

    %Convert long. and colat. in radians
    phi=phi.*deg2rad; dphi=dphi*deg2rad;
    colat=colat.*deg2rad; dcolat = dcolat*deg2rad;

    phimin = phi(1); phimax = phi(end);
    colatmin = colat(1); colatmax = colat(end);

    fprintf(1,['\n Min/Max coordinates in drexm_input.dat for the Eulerian and Lagrangian grids: \n' ...
        ' nx1 = %4d; x1min = %12.5e°; x1max = %12.5e°, dx1 = %12.5e° \n'  ...
        ' nx2 = %4d; x2min = %12.5em; x2max = %12.5em, dx2 = %12.5em - %12.5em \n'  ...
        ' nx3 = %4d; x3min = %12.5e°; x3max = %12.5e°, dx3 = %12.5e° \n'],...
        phinum,phi(1)*rad2deg,phi(end)*rad2deg,dphi*rad2deg,...
        rnum,r(1),r(end),min(diff(r)),max(diff(r)),...
        colatnum,colat(1)*rad2deg,colat(end)*rad2deg,dcolat*rad2deg);

    %D-REX_M rotates the velocity from a grid to the other with the coefficients
    %koef1,koef2: write the nodes where they cannot be computed
    for i = 1:phinum
        for j = 1:colatnum
            [lr,cr]=yin2yang(phi(i),colat(j));
            koef1 = -sin(phi(i))*sin(lr);
            koef2 =  cos(phi(i))/sin(cr);
            if(isnan(koef2) || abs(sin(cr))<1e-10)
                fprintf(1,"\n %d %d %e %e %e %e %e\n",i,j,phi(i)*rad2deg,colat(j)*rad2deg,lr*rad2deg,cr*rad2deg,koef2);
                %return;
            end
        end
    end

    %Check longitude grid
    for i=1:phinum
        if(abs(cos(phi(i))) <1e-10)
            fprintf(1,['\nERROR: cos(phi) is too small at i = %d. \n' ...
                'This means that phi is 90° or 270°, causing problems \n' ...
                'for conversion of velocities from Yin to Yang grids. \n' ...
                'Change phinum and colatnum to even numbers! \n\n'],i);
            return;
        end
    end

    %Number of nodes
    nx1= phinum  ;%number of nodes along axis 1
    nx2= rnum    ;%number of nodes along axis 2
    nx3= colatnum;%number of nodes halong axis 3
    nodenum=nx1*nx2*nx3;

end

%Layer to be plotted
[~,plotlayer] = min(abs(r - (earth_radius - depthplot*1e3)));

names = {'V1','V2','V3','Tk','Pr','Fd'};

%% C) Read CITCOMs output checkpoint files
for f = 20400:20400

    %fname = CITCOMs file, fout = D-REX_M file
    fname = [path, 'GDA.',num2str(f,'%05d'),'.h5'];

    %Read time
    time = double(h5readatt(fname,'/','time')) * t_conversion;
    dt = sec2year*1e5; % duration of the flow of the first file: D-REX_M uses it only for Tinit

    %Output file
    fout=['vtp', num2str(f,'%.5d'),'.h5'];
    if exist(fout,'file'); delete(fout); end

    if(gridmod == 1)
        %The fields are saved cap by cap, compressed with gzip (D-REX_M uncompresses them when loading)
        for n = 1:length(names)
            h5create(fout,['/Nodes/',names{n}],nodenumA*ncaps,'Datatype','single',...
                'ChunkSize',nr*nlon,'Deflate',4,'Shuffle',true);
        end
        layer = zeros(nlon,ncolat,ncaps,length(names));
    else
        %D-REX_M input arrays
        %wt = sum of the weights at each node. Yin nodes: 1:nodenum, Yang nodes: nodenum+1:2*nodenum
        wt=zeros(nodenum*2,1); V1 = wt; V2=V1; V3=V1; Tk = V1; Pr=V1; Fd=V1;
    end

    for cap= 1 : 1: ncaps

        %Load the fields of the given cap
        velocity    = h5read(fname,'/velocity',[1 1 1 1 cap],[3 nr nlon ncolat 1]);
        temperature = h5read(fname,'/temperature',[1 1 1 cap],[nr nlon ncolat 1]);
        viscosity   = h5read(fname,'/viscosity',[1 1 1 cap],[nr nlon ncolat 1]);
        pressure    = h5read(fname,'/pressure',[1 1 1 cap],[nr nlon ncolat 1]);
        stress      = h5read(fname,'/stress',[1 1 1 1 cap],[6 nr nlon ncolat 1]);

        %Extract information for the given cap and vectorize arrays
        x = coord(:,:,:,:,cap);

        %(suffix A = CITCOMs nodes)
        colatA = double(x(1,:,:,:)); colatA = colatA(:);
        phiA   = double(x(2,:,:,:)); phiA = phiA(:);
        rA     = double(x(3,:,:,:)) * earth_radius; rA = rA(:);

        %Convert the velocity and the temperature to SI units
        vel = velocity * velocity_scale;
        V1A = double(vel(2,:,:,:)); V1A = V1A(:); %Vlon   in D-REX_M is V1, while in CITCOMs is V2
        V2A = double(vel(3,:,:,:)); V2A = V2A(:); %Vrad   in D-REX_M is V2, while in CITCOMs is V3
        V3A = double(vel(1,:,:,:)); V3A = V3A(:); %Vcolat in D-REX_M is V3, while in CITCOMs is V1
        TkA = 273.15 + double(temperature(:)) * 2000; %Unscale temperature and add adiabatic gradient
        TkA = TkA + 5e-4*(earth_radius - rA); %add adiabatic gradient 0.5 K/km.
        viscA = double(viscosity(:)) * eta_ref; %Pa s
        %Dynamic pressure of CITCOMs and stress, in Pa
        PrA = double(pressure) * stress_scale;
        ss = stress * stress_scale;

        %The normal stress components contain the mechanical pressure, 
        %need to be subtracted to get the deviatoric stress tensor
        s11 = double(squeeze(ss(1,:,:,:))) + PrA; % sigma_theta_theta
        s22 = double(squeeze(ss(2,:,:,:))) + PrA; % sigma_fi_fi
        s33 = double(squeeze(ss(3,:,:,:))) + PrA; % sigma_r_r
        s12 = double(squeeze(ss(4,:,:,:))); % sigma_theta_fi, sigma_fi_theta
        s13 = double(squeeze(ss(5,:,:,:))); % sigma_theta_r, sigma_r_theta
        s23 = double(squeeze(ss(6,:,:,:))); % sigma_fi_r, sigma_r_fi

        %Set PREM pressure: from here PrA is the total pressure that is saved in the vtp file
        PrA = repmat(PrPREM,nlon*ncolat,1);

        %Second invariant of deviatoric stress tensor
        sIIA = (0.5*(s11.^2 + s22.^2 + s33.^2) + s12.^2 + s13.^2 + s23.^2).^0.5;

        %Second invariant of strain rate tensor (1/s)
        eIIA = sIIA(:)./(2*viscA);

        %Fraction of deformation accommodated by dislocation creep (0 - 1), 
        %from the flow laws of olivine
        FdA = olivinefd(eIIA,TkA,PrA,grainsize);

        %Below 410 km the olivine flow laws are not valid: Fd is given only by
        %fractdislrock in drexm_input.dat
        FdA(earth_radius - rA > 410e3) = 1;


        tic

        if(gridmod == 1)

            %% C1) Save the fields on the original grid
            FA = {V1A,V2A,V3A,TkA,PrA,FdA};
            for n = 1:length(names)
                h5write(fout,['/Nodes/',names{n}],single(FA{n}),(cap-1)*nodenumA+1,nodenumA);
                %Layer to be plotted
                layer(:,:,cap,n) = reshape(FA{n}(plotlayer:nr:end),nlon,ncolat);
            end

            fprintf(1,'\n Ended cap %d, time %e \n',cap,toc);
            continue

        end

        %% C2) Interpolate your grid to Yin-Yang grid
        if(gridmod == 3)

            %Linear interpolation of each column on the regular radial axis
            rq = min(max(r,rcit(1)),rcit(nr));
            V1A = interp1(rcit,reshape(V1A,nr,[]),rq); V1A = V1A(:);
            V2A = interp1(rcit,reshape(V2A,nr,[]),rq); V2A = V2A(:);
            V3A = interp1(rcit,reshape(V3A,nr,[]),rq); V3A = V3A(:);
            TkA = interp1(rcit,reshape(TkA,nr,[]),rq); TkA = TkA(:);
            PrA = interp1(rcit,reshape(PrA,nr,[]),rq); PrA = PrA(:);
            FdA = interp1(rcit,reshape(FdA,nr,[]),rq); FdA = FdA(:);

            phiA   = repmat(phiA(1:nr:end)',rnum,1);   phiA = phiA(:);
            colatA = repmat(colatA(1:nr:end)',rnum,1); colatA = colatA(:);
            rA     = repmat(r,nlon*ncolat,1);

        end

        %Each CITCOMs node gives its values to the 4 nodes of the Yin-Yang cell around it, with
        %the weights of the bilinear interpolation. The sum is then divided by the sum of the
        %weights (normalization). No interpolation along the radius: the radial nodes are the same
        for i = 1 : 1 : rnum*nlon*ncolat

            %Keep longitude in the -pi < lon < pi range
            if(phiA(i) > pi)
                phiA(i) = phiA(i) - 2*pi;
            end

            if(TkA(i)>0)

                for yy = 1:2

                    if yy == 1
                        pp = phiA(i);
                        cc = colatA(i);
                    else
                        %Coord. of YANG grid in the spherical grid
                        [pp,cc]=yin2yang(phiA(i),colatA(i));
                    end

                    if pp >= phimin && pp <= phimax && cc >= colatmin && cc <= colatmax

                        %Cell (i1,i3) that contains the node
                        i1 = floor((pp-phimin)/dphi)+1;
                        if(i1 < 1); i1 = 1; end
                        if(i1 > phinum-1); i1 = phinum-1; end
                        
                        %The columns have the radial nodes of the Yin-Yang grid
                        i2 = mod(i,rnum);
                        %Last node: no residual
                        if i2==0
                            i2=rnum;
                        end

                        i3 = floor((cc-colatmin)/dcolat)+1;
                        if(i3 < 1); i3 = 1; end
                        if(i3 > colatnum-1); i3 = colatnum-1; end


                        %Position in the cell (0-1), and index i4 of the first of its nodes
                        d1 = (pp - phi(i1))/dphi;
                        d3 = (cc - colat(i3))/dcolat;

                        i4 = nodenum*(yy-1) + i2 + (i1-1)*nx2 + (i3-1)*nx1*nx2;

                        %Node (i1,i2,i3)
                        w = (1-d1)*(1-d3);
                        ii = i4;
                        Tk(ii) = Tk(ii) + TkA(i)*w;
                        Pr(ii) = Pr(ii) + PrA(i)*w;
                        Fd(ii) = Fd(ii) + FdA(i)*w;
                        V1(ii) = V1(ii) + V1A(i)*w;
                        V2(ii) = V2(ii) + V2A(i)*w;
                        V3(ii) = V3(ii) + V3A(i)*w;
                        wt(ii) = wt(ii) + w;

                        %Node (i1+1,i2,i3)
                        w = d1*(1-d3);
                        ii = i4+nx2;
                        Tk(ii) = Tk(ii) + TkA(i)*w;
                        Pr(ii) = Pr(ii) + PrA(i)*w;
                        Fd(ii) = Fd(ii) + FdA(i)*w;
                        V1(ii) = V1(ii) + V1A(i)*w;
                        V2(ii) = V2(ii) + V2A(i)*w;
                        V3(ii) = V3(ii) + V3A(i)*w;
                        wt(ii) = wt(ii) + w;

                        %Node (i1,i2,i3+1)
                        w = (1-d1)*d3;
                        ii = i4+nx1*nx2;
                        Tk(ii) = Tk(ii) + TkA(i)*w;
                        Pr(ii) = Pr(ii) + PrA(i)*w;
                        Fd(ii) = Fd(ii) + FdA(i)*w;
                        V1(ii) = V1(ii) + V1A(i)*w;
                        V2(ii) = V2(ii) + V2A(i)*w;
                        V3(ii) = V3(ii) + V3A(i)*w;
                        wt(ii) = wt(ii) + w;

                        %Node (i1+1,i2,i3+1)
                        w = d1*d3;
                        ii = i4+nx2+nx1*nx2;
                        Tk(ii) = Tk(ii) + TkA(i)*w;
                        Pr(ii) = Pr(ii) + PrA(i)*w;
                        Fd(ii) = Fd(ii) + FdA(i)*w;
                        V1(ii) = V1(ii) + V1A(i)*w;
                        V2(ii) = V2(ii) + V2A(i)*w;
                        V3(ii) = V3(ii) + V3A(i)*w;
                        wt(ii) = wt(ii) + w;

                    end

                end


            else
                fprintf(1,'\n External nodes at lon=%e colat=%e rad=%e Tk=%e\n',phiA(i)*rad2deg,colatA(i)*rad2deg,rA(i),TkA(i));
            end

        end

        fprintf(1,'\n Ended cap %d, time %e \n',cap,toc);
        fprintf(1,'\n min lon   = %e, max lon   = %e \n',min(phiA)*rad2deg,max(phiA)*rad2deg);
        fprintf(1,'\n min colat = %e, max colat = %e \n',min(colatA)*rad2deg,max(colatA)*rad2deg);
        fprintf(1,'\n min rad   = %e, max rad   = %e \n',min(rA),max(rA));

    end

    clear velocity vel temperature pressure stress viscosity
    clear s11 s22 s33 s12 s13 s12
    clear x colatA phiA rA V1A V2A V3A TkA PrA ss sIIA eIIA viscA FdA FA

    t=[dt time]; % array with time infos (in sec or adimensional)

    if(gridmod == 1)

        %% D1) Plot spherical surface of the original grid
        for n = 1:length(names)
            plotcaps(loncap,colatcap,r(plotlayer),layer(:,:,:,n),names{n})
        end

        %% E1) Save original grid
        h5create(fout,'/Grid/dims',4);
        h5write(fout,'/Grid/dims',[nr nlon ncolat ncaps]);
        h5create(fout,'/Grid/R',nr);
        h5write(fout,'/Grid/R',r);
        h5create(fout,'/Grid/lon',nlon*ncolat*ncaps);
        h5write(fout,'/Grid/lon',loncap(:));
        h5create(fout,'/Grid/colat',nlon*ncolat*ncaps);
        h5write(fout,'/Grid/colat',colatcap(:));

        %Save time constraints
        h5writeatt(fout,'/','Time',t);

        continue

    end

    %Yin-Yang grid: complete the fields. Three steps: normalization, empty nodes, boundary nodes
    %Normalization: divide by the sum of the weights. The nodes without weights are empty
    enum = 0;
    for yy = 1:2
        for i1=1:phinum
            for i2=1:rnum
                for i3=1:colatnum

                    i4 = nodenum*(yy-1) + i2 + (i1-1)*nx2 + (i3-1)*nx1*nx2;

                    if(wt(i4))
                        Tk(i4) = Tk(i4)/wt(i4);
                        Pr(i4) = Pr(i4)/wt(i4);
                        Fd(i4) = Fd(i4)/wt(i4);
                        V1(i4) = V1(i4)/wt(i4);
                        V2(i4) = V2(i4)/wt(i4);
                        V3(i4) = V3(i4)/wt(i4);

                    else
                        enum = enum + 1;
                        fprintf(1,'\nEmpty cell at yy=%d i1=%d i2=%d i3=%d i4=%d \n',yy,i1,i2,i3,i4);
                        empty(enum,1:5) = [yy,i1,i2,i3,i4];
                    end

                end
            end
        end
    end

    %Fill empty cells with the mean of the nodes around them (they are present when the
    %Yin-Yang grid is finer than the CITCOMs grid)
    if(1==1)

        for yy = 1:2
            for i1=1:phinum
                for i2=1:rnum
                    for i3=1:colatnum

                        i4 = nodenum*(yy-1) + i2 + (i1-1)*nx2 + (i3-1)*nx1*nx2;

                        if(wt(i4)==0 || isnan(Tk(i4)) || isnan(Pr(i4)) || isnan(Fd(i4)) || isnan(V1(i4)) || isnan(V2(i4)) || isnan(V3(i4)))

                            i1min=i1-1; if i1min<1; i1min=1; end
                            i2min=i2-1; if i2min<1; i2min=1; end
                            i3min=i3-1; if i3min<1; i3min=1; end
                            i1max=i1+1; if i1max>phinum; i1max = phinum; end
                            i2max=i2+1; if i2max>rnum; i2max = rnum; end
                            i3max=i3+1; if i3max>colatnum; i3max = colatnum; end

                            if(isnan(Tk(i4)))
                                a=1;
                            end

                            emptynum = 0;
                            for ii1=i1min:i1max
                                for ii2=i2min:i2max
                                    for ii3=i3min:i3max

                                        ii4 = nodenum*(yy-1) + ii2 + (ii1-1)*nx2 + (ii3-1)*nx1*nx2;

                                        if ii4~=i4 && isnan(Tk(i4)) == false
                                            emptynum = emptynum + 1;
                                            Tk(i4) = Tk(i4) + Tk(ii4);
                                            Pr(i4) = Pr(i4) + Pr(ii4);
                                            Fd(i4) = Fd(i4) + Fd(ii4);
                                            V1(i4) = V1(i4) + V1(ii4);
                                            V2(i4) = V2(i4) + V2(ii4);
                                            V3(i4) = V3(i4) + V3(ii4);
                                        end
                                    end
                                end
                            end

                            if(emptynum > 0)
                                Tk(i4) = Tk(i4)/emptynum;
                                Pr(i4) = Pr(i4)/emptynum;
                                Fd(i4) = Fd(i4)/emptynum;
                                V1(i4) = V1(i4)/emptynum;
                                V2(i4) = V2(i4)/emptynum;
                                V3(i4) = V3(i4)/emptynum;
                            end

                        end

                    end
                end
            end
        end

    end

    %Boundary nodes: they receive values only from the cells on their inner side. The values are
    %then interpolated from the other grid, where these nodes are inside
    for yy = 1:2
        for i1=1:phinum
            for i2=1:rnum
                for i3=1:colatnum

                    i4 = nodenum*(yy-1) + i2 + (i1-1)*nx2 + (i3-1)*nx1*nx2;

                    if(i1==1 || i1==phinum || i3==1 || i3==colatnum)

                        %Position in the other grid (pp,cc), its cell (i11,i33) and the first node i44
                        [pp,cc]=yin2yang(phi(i1),colat(i3));

                        i11 = floor((pp-phimin)/dphi)+1;
                        i33 = floor((cc-colatmin)/dcolat)+1;

                        d1 = (pp - phi(i11))/dphi;
                        d3 = (cc - colat(i33))/dcolat;

                        i44 = nodenum*(2-yy) + i2 + (i11-1)*nx2 + (i33-1)*nx1*nx2;

                        Tk(i4) = Tk(i44)*(1-d1)*(1-d3) + Tk(i44+nx2)*d1*(1-d3) + ...
                            Tk(i44+nx1*nx2)*(1-d1)*d3 + Tk(i44+nx2+nx1*nx2)*d1*d3;

                        Pr(i4) = Pr(i44)*(1-d1)*(1-d3) + Pr(i44+nx2)*d1*(1-d3) + ...
                            Pr(i44+nx1*nx2)*(1-d1)*d3 + Pr(i44+nx2+nx1*nx2)*d1*d3;

                        Fd(i4) = Fd(i44)*(1-d1)*(1-d3) + Fd(i44+nx2)*d1*(1-d3) + ...
                            Fd(i44+nx1*nx2)*(1-d1)*d3 + Fd(i44+nx2+nx1*nx2)*d1*d3;

                        V1(i4) = V1(i44)*(1-d1)*(1-d3) + V1(i44+nx2)*d1*(1-d3) + ...
                            V1(i44+nx1*nx2)*(1-d1)*d3 + V1(i44+nx2+nx1*nx2)*d1*d3;

                        V2(i4) = V2(i44)*(1-d1)*(1-d3) + V2(i44+nx2)*d1*(1-d3) + ...
                            V2(i44+nx1*nx2)*(1-d1)*d3 + V2(i44+nx2+nx1*nx2)*d1*d3;

                        V3(i4) = V3(i44)*(1-d1)*(1-d3) + V3(i44+nx2)*d1*(1-d3) + ...
                            V3(i44+nx1*nx2)*(1-d1)*d3 + V3(i44+nx2+nx1*nx2)*d1*d3;

                    end
                end
            end
        end
    end


    %% D2) Plot spherical surface to check interpolation
    Tk1 = zeros(phinum,colatnum); Tk2 = Tk1;
    Pr1 = Tk1; Pr2 = Pr1;
    Fd1 = Pr1; Fd2 = Pr1;
    V11 = Pr1; V21 = Pr1;
    V12 = Pr1; V22 = Pr1;
    V13 = Pr1; V23 = Pr1;

    %Select layer
    i2 = plotlayer;

    %Extract layer for both Yin and Yang grids
    for i1 = 1:nx1
        for i3 = 1:nx3

            i5 = i1 + (i3-1)*nx1;
            i4 = i2 + (i1-1)*nx2 + (i3-1)*nx1*nx2;

            %Yin grid
            Tk1(i5) = Tk(i4);
            Pr1(i5) = Pr(i4);
            Fd1(i5) = Fd(i4);
            V11(i5) = V1(i4);
            V12(i5) = V2(i4);
            V13(i5) = V3(i4);
            
            %Yang grid
            Tk2(i5) = Tk(i4+nodenum);
            Pr2(i5) = Pr(i4+nodenum);
            Fd2(i5) = Fd(i4+nodenum);
            V21(i5) = V1(i4+nodenum);
            V22(i5) = V2(i4+nodenum);
            V23(i5) = V3(i4+nodenum);

        end
    end


    %Plot the layer for YIN-YANG grids
    plotyinyang(phi,r(i2),colat,Tk1,Tk2,'Tk')
    plotyinyang(phi,r(i2),colat,Pr1,Pr2,'Pr')
    plotyinyang(phi,r(i2),colat,Fd1,Fd2,'Fd')
    plotyinyang(phi,r(i2),colat,V11,V21,'V1')
    plotyinyang(phi,r(i2),colat,V12,V22,'V2')
    plotyinyang(phi,r(i2),colat,V13,V23,'V3')

    %% E2) Save arrays in HDF5 format files

    % Save Yin-Yang grid
    h5create(fout,'/Grid/X1',size(phi));
    h5write(fout,'/Grid/X1',phi);
    h5create(fout,'/Grid/X2',size(r));
    h5write(fout,'/Grid/X2',r);
    h5create(fout,'/Grid/X3',size(colat));
    h5write(fout,'/Grid/X3',colat);

    % Save fields interpolated to the Yin-Yang grid, compressed with gzip
    % (D-REX_M uncompresses them when loading)
    FA = {V1,V2,V3,Tk,Pr,Fd};
    for n = 1:length(names)
        h5create(fout,['/Nodes/',names{n}],nodenum*2,'Datatype','single',...
            'ChunkSize',nx1*nx2,'Deflate',4,'Shuffle',true);
        h5write(fout,['/Nodes/',names{n}],single(FA{n}));
    end

    %Save time constraints 
    h5writeatt(fout,'/','Time',t);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function Fd = olivinefd(eII,T,P,d)

% Fraction of deformation accommodated by dislocation creep in dry olivine
% with diffusion and dislocation creep active at the same stress s (MPa):
%
%   eII = Adiff*s + Adisl*s^3.5 ;   Fd = Adisl*s^3.5/eII
%
% eII = second invariant of the strain rate tensor (1/s), T (K), P (Pa),
% d = grain size (mm). Flow laws of Hirth and Kohlstedt (2003), activation
% energies and volumes as in Becker (2006, GJI). The factors 1.5 and 5.92
% convert the laboratory uniaxial tests to second invariants.

R = 8.314;
n = 3.5;

%Logarithm of Adiff (1/(MPa s)) and Adisl (1/(MPa^3.5 s))
lAdiff = log(1.5 *1.5e9) - 3*log(d*1e3) - (375e3 +  6e-6*P)./(R*T);
lAdisl = log(5.92*1.1e5)                - (530e3 + 14e-6*P)./(R*T);

leII = log(max(eII,1e-30));

%Solve for x = log(s) with the Newton method. First guess: the stress of
%the weakest mechanism
x = min(leII - lAdiff,(leII - lAdisl)/n);
for it = 1:50
    e1 = exp(lAdiff +   x - leII); %diffusion creep/total
    e2 = exp(lAdisl + n*x - leII); %dislocation creep/total
    dx = log(e1 + e2).*(e1 + e2)./(e1 + n*e2);
    x = x - dx;
    if max(abs(dx(:))) < 1e-8; break; end
end

Fd = e2./(e1 + e2);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function plotcaps(lon,colat,R,C,titlename)

%Plot the caps of the original CITCOMs grid at given radius
%lon, colat, C = arrays (nlon,ncolat,ncaps)

figure
hold on
for cap=1:size(C,3)
    X=R*sin(colat(:,:,cap)).*cos(lon(:,:,cap));
    Y=R*sin(colat(:,:,cap)).*sin(lon(:,:,cap));
    Z=R*cos(colat(:,:,cap));
    surf(X,Y,Z,C(:,:,cap))
end
hold off
shading interp
axis equal
view(3)
grid on
colorbar
title([titlename,' - R = ',num2str(R/1e3), ' km'])
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function plotyinyang(phi,R,colat,C1,C2,titlename)

%YIN grid at given radius
phinum = size(phi,2);
colatnum = size(colat,2);

X=zeros(phinum,colatnum); Y=X; Z=X;
%C=ones(phinum,colatnum);
%YIN grid
for p=1:phinum
    for c=1:colatnum
        X(p,c)=R*sin(colat(c))*cos(phi(p));
        Y(p,c)=R*sin(colat(c))*sin(phi(p));
        Z(p,c)=R*cos(colat(c));
    end
end

%YANG grid at given radius
X1=zeros(phinum,colatnum); Y1=X1; Z1=X1;
for p=1:phinum
    for c=1:colatnum

        %Convert YANG grid coordinates into YIN coord. system
        [pp,cc]=yin2yang(phi(p),colat(c));

        X1(p,c)=R*sin(cc)*cos(pp);
        Y1(p,c)=R*sin(cc)*sin(pp);
        Z1(p,c)=R*cos(cc);
    end
end

%Plot YIN YANG grids
figure
surf(X,Y,Z,C1)
hold on
surf(X1,Y1,Z1,C2)
hold off
shading interp
colorbar
title([titlename,' - R = ',num2str(R/1e3), ' km'])
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%Longitude and colatitude (radians) of a point of a grid in the other grid. The
%Yang grid is the Yin grid rotated: x -> -x, y -> z, z -> y. The same function is used
%from Yin to Yang and from Yang to Yin
function [pp,cc]=yin2yang(p,c)
%cosmc = cosine of the new colatitude, limited to avoid rounding errors
sinl=sin(p);
cosl=cos(p);
sinc=sin(c);
cosc=cos(c);
cosmc=sinl*sinc;
if(cosmc<-1.0); cosmc=-1.0; end
if(cosmc> 1.0); cosmc= 1.0; end

%New long. and colat.
pp=atan2(cosc,-sinc*cosl);
cc=acos(cosmc);
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%Preliminary Reference Earth Model. Only radius and pressure are used here
function [PREM] = prem

%Depth(km) Radius(km) vp(km/s) vs(km/s) ρ(g/cm3) Qµ Qκ P(GPa) 
PREM = [...
0.0 6371.0 1.45 0.00 1.02 0.0 57823.0 0.0;
3.0 6368.0 1.45 0.00 1.02 0.0 57823.0 0.0;
3.0 6368.0 5.80 3.20 2.60 600.0 57823.0 0.0;
15.0 6356.0 5.80 3.20 2.60 600.0 57823.0 0.3;
15.0 6356.0 6.80 3.90 2.90 600.0 57823.0 0.3;
24.4 6346.6 6.80 3.90 2.90 600.0 57823.0 0.6;
24.4 6346.6 8.11 4.49 3.38 600.0 57823.0 0.6;
71.0 6300.0 8.08 4.47 3.38 600.0 57823.0 2.2;
80.0 6291.9 8.08 4.47 3.37 600.0 57823.0 2.5;
80.0 6291.0 8.08 4.47 3.37 80.0 57823.0 2.5;
171.0 6200.0 8.02 4.44 3.36 80.0 57823.0 5.5;
220.0 6151.0 7.99 4.42 3.36 80.0 57823.0 7.1;
220.0 6151.0 8.56 4.62 3.44 143.0 57823.0 7.1;
271.0 6100.0 8.66 4.68 3.47 143.0 57823.0 8.9;
371.0 6000.0 8.85 4.75 3.53 143.0 57823.0 12.3;
400.0 5971.0 8.91 4.77 3.54 143.0 57823.0 13.4;
400.0 5971.0 9.13 4.93 3.72 143.0 57823.0 13.4;
471.0 5900.0 9.50 5.14 3.81 143.0 57823.0 16.0;
571.0 5800.0 10.01 5.43 3.94 143.0 57823.0 19.9;
600.0 5771.0 10.16 5.52 3.98 143.0 57823.0 21.0;
600.0 5771.0 10.16 5.52 3.98 143.0 57823.0 21.0;
670.0 5701.0 10.27 5.57 3.99 143.0 57823.0 23.8;
670.0 5701.0 10.75 5.95 4.38 312.0 57823.0 23.8;
771.0 5600.0 11.07 6.24 4.44 312.0 57823.0 28.3;
871.0 5500.0 11.24 6.31 4.50 312.0 57823.0 32.8;
971.0 5400.0 11.42 6.38 4.56 312.0 57823.0 37.3;
1071.0 5300.0 11.58 6.44 4.62 312.0 57823.0 41.9;
1171.0 5200.0 11.78 6.50 4.68 312.0 57823.0 46.5;
1271.0 5100.0 11.88 6.56 4.73 312.0 57823.0 51.2;
1371.0 5000.0 12.02 6.62 4.79 312.0 57823.0 55.9;
1471.0 4900.0 12.16 6.67 4.84 312.0 57823.0 60.7;
1571.0 4800.0 12.29 6.73 4.90 312.0 57823.0 65.5;
1671.0 4700.0 12.42 6.78 4.95 312.0 57823.0 70.4;
1771.0 4600.0 12.54 6.83 5.00 312.0 57823.0 75.4;
1871.0 4500.0 12.67 6.87 5.05 312.0 57823.0 80.4;
1971.0 4400.0 12.78 6.92 5.11 312.0 57823.0 85.5;
2071.0 4300.0 12.90 6.97 5.16 312.0 57823.0 90.6;
2171.0 4200.0 13.02 7.01 5.21 312.0 57823.0 95.8;
2271.0 4100.0 13.13 7.06 5.26 312.0 57823.0 101.1;
2371.0 4000.0 13.25 7.10 5.31 312.0 57823.0 106.4;
2471.0 3900.0 13.36 7.14 5.36 312.0 57823.0 111.9;
2571.0 3800.0 13.48 7.19 5.41 312.0 57823.0 117.4;
2671.0 3700.0 13.60 7.23 5.46 312.0 57823.0 123.0;
2741.0 3630.0 13.68 7.27 5.49 312.0 57823.0 127.0;
2771.0 3600.0 13.69 7.27 5.51 312.0 57823.0 128.8;
2871.0 3500.0 13.71 7.26 5.56 312.0 57823.0 134.6;
2891.0 3480.0 13.72 7.26 5.57 312.0 57823.0 135.8;
2891.0 3480.0 8.06 0.00 9.90 0.0 57823.0 135.8;
2971.0 3400.0 8.20 0.00 10.03 0.0 57823.0 144.2;
3071.0 3300.0 8.36 0.00 10.18 0.0 57823.0 154.8;
3171.0 3200.0 8.51 0.00 10.33 0.0 57823.0 165.2;
3271.0 3100.0 8.66 0.00 10.47 0.0 57823.0 175.5;
3371.0 3000.0 8.80 0.00 10.60 0.0 57823.0 185.7;
3471.0 2900.0 8.93 0.00 10.73 0.0 57823.0 195.8;
3571.0 2800.0 9.05 0.00 10.85 0.0 57823.0 205.7;
3671.0 2700.0 9.17 0.00 10.97 0.0 57823.0 215.4;
3771.0 2600.0 9.28 0.00 11.08 0.0 57823.0 224.9;
3871.0 2500.0 9.38 0.00 11.19 0.0 57823.0 234.2;
3971.0 2400.0 9.48 0.00 11.29 0.0 57823.0 243.3;
4071.0 2300.0 9.58 0.00 11.39 0.0 57823.0 252.2;
4171.0 2200.0 9.67 0.00 11.48 0.0 57823.0 260.8;
4271.0 2100.0 9.75 0.00 11.57 0.0 57823.0 269.1;
4371.0 2000.0 9.84 0.00 11.65 0.0 57823.0 277.1;
4471.0 1900.0 9.91 0.00 11.73 0.0 57823.0 284.9;
4571.0 1800.0 9.99 0.00 11.81 0.0 57823.0 292.3;
4671.0 1700.0 10.06 0.00 11.88 0.0 57823.0 299.5;
4771.0 1600.0 10.12 0.00 11.95 0.0 57823.0 306.2;
4871.0 1500.0 10.19 0.00 12.01 0.0 57823.0 312.7;
4971.0 1400.0 10.25 0.00 12.07 0.0 57823.0 318.9;
5071.0 1300.0 10.31 0.00 12.12 0.0 57823.0 324.7;
5149.5 1221.5 10.36 0.00 12.17 0.0 57823.0 329.0;
5149.5 1221.5 11.03 3.50 12.76 84.6 57823.0 329.0;
5171.0 1200.0 11.04 3.51 12.77 84.6 57823.0 330.2;
5271.0 1100.0 11.07 3.54 12.82 84.6 57823.0 335.5;
5371.0 1000.0 11.11 3.56 12.87 84.6 57823.0 340.4;
5471.0 900.0 11.14 3.58 12.91 84.6 57823.0 344.8;
5571.0 800.0 11.16 3.60 12.95 84.6 57823.0 348.8;
5671.0 700.0 11.19 3.61 12.98 84.6 57823.0 352.2;
5771.0 600.0 11.21 3.63 13.01 84.6 57823.0 355.4;
5871.0 500.0 11.22 3.64 13.03 84.6 57823.0 358.0;
5971.0 400.0 11.24 3.65 13.05 84.6 57823.0 360.2;
6071.0 300.0 11.25 3.66 13.07 84.6 57823.0 361.8;
6171.0 200.0 11.26 3.66 13.08 84.6 57823.0 363.0;
6271.0 100.0 11.26 3.67 13.09 84.6 57823.0 363.7;
6371.0 0.0 11.26 3.67 13.09 84.6 57823.0 364.0];

end