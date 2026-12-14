double gaussVar(double mu,double sig,struct PARAINPUT *p)
{
    double gauss_r,v1,v2,gauss_var;
    gauss_r=2.0;
    while(gauss_r>=1.0)
    {
        v1=2.0*gsl_rng_uniform(p->gsl_r)-1.0;
        v2=2.0*gsl_rng_uniform(p->gsl_r)-1.0;
        gauss_r = v1*v1 + v2*v2;
    }
    gauss_var=v1*sqrt(-2.0*log(gauss_r)/gauss_r);
    gauss_var=mu+sig*gauss_var;

    return gauss_var;
}

void vnlist(struct PARAINPUT *p, struct SYSTEM *box)
{
	int i,j;
	int neigcount_i,neigcount_j;

	double rX,rY,rZ,r;

	double spam = 0.33333*(pow(p->ellai*p->ellbi,1.6) + pow(p->ellai*p->ellci,1.6) + pow(p->ellbi*p->ellci,1.6));
	double surf = 4.0*M_PI*pow(spam,1.0/1.6);
	double avesep = 2.0*pow(p->surfPhi*4.0*surf/(M_PI*p->nSurfBasicPoints),0.5); // N*pi*r^2/surf = phi (sep = 2*r)
	printf("recreating full surf neighlist -- %f\n",p->surfNeighfact);

	for(i=0;i<p->nSurfPoints;i++)
	{
		box->surfNeigh[i][0]=0;
	}
	// NOTE: populate surface neighlist
	for(i=0;i<p->nSurfPoints;i++)
	{
		neigcount_i=box->surfNeigh[i][0];

		for(j=0;j<p->nSurfPoints;j++)
		{
			if(j>i)
			{
				rX = box->surfFundx[j] - box->surfFundx[i];
				rY = box->surfFundy[j] - box->surfFundy[i];
				rZ = box->surfFundz[j] - box->surfFundz[i];

				r=rX*rX+rY*rY+rZ*rZ;

				if(r<sqr(p->surfNeighfact*avesep))
				{
					neigcount_i++;
					box->surfNeigh[i][neigcount_i]=j;
					neigcount_j = box->surfNeigh[j][0] + 1;
					box->surfNeigh[j][neigcount_j]=i;
					box->surfNeigh[j][0] = neigcount_j;
				}
			}
		}
		box->surfNeigh[i][0]=neigcount_i;


		box->surfdispX[i]=0.0;
		box->surfdispY[i]=0.0;
		box->surfdispZ[i]=0.0;
	}
	printf("finished surf neighlist - %d %d %d\n",box->surfNeigh[0][0],box->surfNeigh[p->nSurfBasicPoints-1][0],box->surfNeigh[p->nSurfBasicPoints+1][0]);

	box->maxsurfdispsq=0.0;
}

void vnlistpar(int par,struct SYSTEM *box,double delx,double dely,double delz,struct PARAINPUT *p)
{
	int j,lcount=0,neigcount;
	double rijsq,Xij,Yij,Zij;
	double displacesq, neipar;
	double spam = 0.33333*(pow(p->ellai*p->ellbi,1.6) + pow(p->ellai*p->ellci,1.6) + pow(p->ellbi*p->ellci,1.6));
	double surf = 4.0*M_PI*pow(spam,1.0/1.6);
	double avesep = 2.0*pow(p->surfPhi*4.0*surf/(M_PI*p->nSurfBasicPoints),0.5); // N*pi*r^2/surf = phi (sep = 2*r)

	displacesq=sqr(box->surfdispX[par]+delx)+sqr(box->surfdispY[par]+dely)+sqr(box->surfdispZ[par]+delz);

	if(displacesq>sqr(0.1*0.5*avesep))
	{

		for(j=0;j<p->nSurfPoints;j++)
		{
			if(j!=par)
			{
				Xij=box->surfFundx[j]-box->surfFundx[par];
				Yij=box->surfFundy[j]-box->surfFundy[par];
				Zij=box->surfFundz[j]-box->surfFundz[par];

				rijsq=Xij*Xij+Yij*Yij+Zij*Zij;
				if(rijsq<sqr(p->surfNeighfact*avesep))
				{
					lcount++;
					box->surfneigpar[lcount]=j;
				}
			}
		}
		box->surfneigpar[0]=lcount;
		box->surfdispX[par] = 0.0;
		box->surfdispY[par] = 0.0;
		box->surfdispZ[par] = 0.0;
	}
	else
	{
		neigcount=box->surfNeigh[par][0];
		for(j=1;j<=neigcount;j++)
		{
			box->surfneigpar[j]=box->surfNeigh[par][j];
		}
		box->surfneigpar[0]=neigcount;


	}
}

void update(int par,struct PARAINPUT *p,struct SYSTEM *box)
{
	double displacesq;
	double spam = 0.33333*(pow(p->ellai*p->ellbi,1.6) + pow(p->ellai*p->ellci,1.6) + pow(p->ellbi*p->ellci,1.6));
	double surf = 4.0*M_PI*pow(spam,1.0/1.6);
	double avesep = 2.0*pow(p->surfPhi*4.0*surf/(M_PI*p->nSurfBasicPoints),0.5); // N*pi*r^2/surf = phi (sep = 2*r)
	displacesq=sqr(box->surfdispX[par])+sqr(box->surfdispY[par])+sqr(box->surfdispZ[par]);
	box->maxsurfdispsq=MAX(box->maxsurfdispsq,displacesq);

	if(box->maxsurfdispsq>sqr(0.1*0.5*avesep))
	{
		printf("updating neiglist cus %d moved %f - %f %f %f\n",par,box->maxsurfdispsq,box->surfdispX[par],box->surfdispY[par],box->surfdispZ[par]);
		box->maxsurfdispsq=0.0;

		vnlist(&(*p),&(*box));
	}
}

double FundEnSurf(struct PARAINPUT *p, struct SYSTEM *box,int par)
{

	// subroutine to calculate energy cost of current set of fundamental points
	int i,j,ii,n1,jj,neipar,ch;
	double en=0.0;

	double diffX,diffY,diffZ;
	double spamx,spamy,spamz,fundx,fundy,fundz;
	double rij,rijsq,invrij,r0,ff,patchcut;
	double spam = 0.33333*(pow(p->ellai*p->ellbi,1.6) + pow(p->ellai*p->ellci,1.6) + pow(p->ellbi*p->ellci,1.6));
	double surf = 4.0*M_PI*pow(spam,1.0/1.6);
	double avesep = 2.0*pow(p->surfPhi*4.0*surf/(M_PI*p->nSurfBasicPoints),0.5); // N*pi*r^2/surf = phi (sep = 2*r)
	double attrst = p->surfNeighfact - 0.3;
	double attrend = p->surfNeighfact - 0.1;
	double repulend = 0.8;

	if(box->surfActive[par]==0)
		return 0.0;
	fundx = box->surfFundx[par];
	fundy = box->surfFundy[par];
	fundz = box->surfFundz[par];

	rijsq = fabs(sqr(fundx/p->ella) + sqr(fundy/p->ellb) + sqr(fundz/p->ellc) - 1);

// // 		printf("we should never see this, cus of new planar displacement routine - %d %f -- %f %f %f (%f %f %f)\n",par,sqrt(rijsq),fundx,fundy,fundz,p->ella,p->ellb,p->ellc);
	if(rijsq > sqr(0.05*avesep) && rijsq < sqr(1.2*box->maxOffEll))
	{
		rij = sqrt(rijsq);



		en += p->surfSpringSelf*exp(1.0/(0.05*avesep - rij))/(1.2*box->maxOffEll - rij); // constrained to be within 0.1 of avesep away from ellipsoid surface

	}

	// find neighbours of i for cross interaction
	for(jj=1;jj<=box->surfneigpar[0];jj++)
	{
		// avoid double counting
		j = box->surfneigpar[jj];
		if(box->surfActive[j]==0)
			continue;


		// find cross interaction

		diffX = box->surfFundx[j] - box->surfFundx[par];
		diffY = box->surfFundy[j] - box->surfFundy[par];
		diffZ = box->surfFundz[j] - box->surfFundz[par];

		rijsq = diffX*diffX + diffY*diffY + diffZ*diffZ;
		rij = sqrt(rijsq);
		invrij = 1.0/rij;

		// attractive exponential
		if(rij > attrst*avesep && rij < attrend*avesep)
		{
			en += p->surfSpringSelf*exp(1.0/(attrst*avesep - rij))/(attrend*avesep - rij);
		}
		// repulsive potential
		if(rij < repulend*avesep && rij > box->minsep)
		{
			en += p->surfSpringSelf*exp(1.0/(rij - repulend*avesep))/(rij - box->minsep);
		}

		if(rij < box->minsep)
		{
			patchcut = box->minsep;
			en += p->surfSpringCross*(p->surftauinv/p->surfDiffu)*pow((1-rij/patchcut),2.5);
		}

	}

	return en;

}


void MCRelaxSurf(struct PARAINPUT *p, struct SYSTEM *box,int tsim)
{

	// subroutine to perform MC relaxation for surf Fund points to the new geometry

	double debugen=0.0;
	double en,olden,deltaen,rand,prob;
	double oldX,oldY,oldZ,rX,rY,rZ,r;
	double delx,dely,delz,spamx,spamy,spamdist;
	int i,ii,j,jj,random,neigcount_i,neigcount_j,novlap;

	// rotation matrix things
	double surfplane[3],rotmat[9],surfdisp[3];
	double surfplanenorm,costheta,sintheta,u1,u2;

	vnlist(p,box); // update neighbourlist

	en=olden=0.0;
	for(i=0;i<p->nSurfPoints;i++)
	{
		vnlistpar(i,box,0.0,0.0,0.0,p);
		en +=FundEnSurf(p,box,i);
	}
	olden=en;
	double storeen = en;
	double currminsep = 0.0;
	double currmaxoffell = 0.0;
	printf("doing MC relax, starting en %f -set old %f\n",en,olden);

	double spam = 0.33333*(pow(p->ellai*p->ellbi,1.6) + pow(p->ellai*p->ellci,1.6) + pow(p->ellbi*p->ellci,1.6));
	double surf = 4.0*M_PI*pow(spam,1.0/1.6);
	double avesep = 2.0*pow(p->surfPhi*4.0*surf/(M_PI*p->nSurfBasicPoints),0.5); // N*pi*r^2/surf = phi (sep = 2*r)
	for(int t=0;t<tsim;t++)
	{
		for(i=0;i<p->nSurfBasicPoints;i++)
		{
			random=(int) (p->nSurfBasicPoints*gsl_rng_uniform(p->gsl_r));
			if(random <0.0)
				random=0;
			if(random>=p->nSurfPoints)
			   random=p->nSurfPoints-1;

			// create vnlistpar for zero displace
			if(box->surfActive[random]==0)
				continue;

			vnlistpar(random,box,0.0,0.0,0.0,p); // un-updated neiglist
			olden = FundEnSurf(p,box,random); //

			// displace this particle

			oldX = box->surfFundx[random];
			oldY = box->surfFundy[random];
			oldZ = box->surfFundz[random];


			/// naive displacement


			/// implement a 2D displacement in the tangent plane at the current point -- done by using a delx,dely,0 displacement and identifying the isometry with current tangent plane
			spamx = 2.0*gsl_rng_uniform(p->gsl_r)-1.0;
			spamy = 2.0*gsl_rng_uniform(p->gsl_r)-1.0;

			surfplane[0] = 2.0*oldX/(p->ella*p->ella);
			surfplane[1] = 2.0*oldY/(p->ellb*p->ellb);
			surfplane[2] = 2.0*oldZ/(p->ellc*p->ellc);
			surfplanenorm = sqrt(surfplane[0]*surfplane[0]+surfplane[1]*surfplane[1]+surfplane[2]*surfplane[2]);

			surfplane[0] /= surfplanenorm;
			surfplane[1] /= surfplanenorm;
			surfplane[2] /= surfplanenorm;

			costheta = (0.0*surfplane[0] + 0.0*surfplane[1] + 1.0*surfplane[2]);
			sintheta = sqrt(1-costheta*costheta);
			u1 = surfplane[0]/(sqrt(surfplane[0]*surfplane[0] + surfplane[1]*surfplane[1]));
			u2 = surfplane[1]/(sqrt(surfplane[0]*surfplane[0] + surfplane[1]*surfplane[1]));

			rotmat[0] = costheta + u1*u1*(1-costheta);
			rotmat[1] = u1*u2*(1-costheta);
			rotmat[2] = u2*sintheta;

			rotmat[3] = rotmat[1];
			rotmat[4] = costheta + u2*u2*(1-costheta);
			rotmat[5] = -u1*sintheta;
			rotmat[6] = -rotmat[2];
			rotmat[7] = -rotmat[5];
			rotmat[8] = costheta;

			delx = rotmat[0]*spamx + rotmat[1]*spamy;
			dely = rotmat[3]*spamx + rotmat[4]*spamy;
			delz = rotmat[6]*spamx + rotmat[7]*spamy;
			spamdist = sqrt(delx*delx + dely*dely+delz*delz);


			delx /= 1000.0*spamdist;
			dely /= 1000.0*spamdist;
			delz /= 1000.0*spamdist;

			// delx,dely,delz here are small displacements in the tangent plane of the ellipse at oldx,oldy,oldz.


			delx += 0.001*(2.0*gsl_rng_uniform(p->gsl_r)-1.0);
			dely += 0.001*(2.0*gsl_rng_uniform(p->gsl_r)-1.0);
			delz += 0.001*(2.0*gsl_rng_uniform(p->gsl_r)-1.0);

			box->surfFundx[random] += delx;
			box->surfFundy[random] += dely;
			box->surfFundz[random] += delz;



			// update vnlistpar here
			vnlistpar(random,box,delx,dely,delz,p); // possibly updated

			en = FundEnSurf(p,box,random);

			deltaen = en - olden;

			prob = exp(-100000*deltaen); // temp =0.1 (NOTE: Re-parameterise)

			rand = gsl_rng_uniform(p->gsl_r);
			if(rand < prob)
			{
				// accept
				storeen +=deltaen;
				// update dispX,dispY,dispZ here
				box->surfdispX[random] +=delx;
				box->surfdispY[random] +=dely;
				box->surfdispZ[random] +=delz;

				// check if neighlist needs to be updated
				update(random,p,box);

			}
			else
			{
				box->surfFundx[random] = oldX;
				box->surfFundy[random] = oldY;
				box->surfFundz[random] = oldZ;
			}

		}

		if(t%((int)(0.02*tsim)) == 0 || t==0)
		{
			debugen=0.0;
			vnlist(p,box); // update neighbourlist
			for(i=0;i<p->nSurfBasicPoints;i++)
			{
				vnlistpar(i,box,0.0,0.0,0.0,p);
				debugen += FundEnSurf(p,box,i);
			}
			printf("%d current MC energy -- %f %f\n",t,debugen,avesep);

			/// check minsep again
			currminsep = p->ellai;
			currmaxoffell = box->maxOffEll;
			for(i=0;i<p->nSurfBasicPoints-1;i++)
			{
				if(box->surfActive[i]==0)
					continue;
				for(j=i+1;j<p->nSurfBasicPoints;j++)
				{
					if(box->surfActive[j]==0)
						continue;
					delx = box->surfFundx[j] - box->surfFundx[i];
					dely = box->surfFundy[j] - box->surfFundy[i];
					delz = box->surfFundz[j] - box->surfFundz[i];

					spamdist = sqrt(delx*delx + dely*dely + delz*delz);

					if(spamdist < currminsep)
					{
						currminsep = spamdist;
					}

				}

				// update the max off lattice also
				delx = box->surfFundx[i];
				dely = box->surfFundy[i];
				delz = box->surfFundz[i];

				spamdist = fabs(sqr(delx/p->ellai) + sqr(dely/p->ellbi) + sqr(delz/p->ellci) - 1);
				if(spamdist > sqr(currmaxoffell))
					currmaxoffell = sqrt(spamdist);

			}
			if(t==0)
				box->minsep = currminsep;
			else
				box->minsep = MAX(currminsep,box->minsep); // + 0.004;// 50*0.002 always less than 0.1 so that's the max increase in minsep
// 			if
			box->maxOffEll = MIN(currmaxoffell,box->maxOffEll);


			if(box->minsep > 0.8*avesep)
			{
				printf("ideal minimum separation achieved at %d\n",t);
				box->minsep = 0.8*avesep;
			}
			printf("min sep at step %d -- < thresh (%f/%f):  glob min %f (or this min %f) --- max off ell %f (or %f)  : 2xsurfrad (%f) >\n",t,0.49*avesep,0.8*avesep,box->minsep,currminsep,box->maxOffEll,currmaxoffell,avesep);
		}
	}
	printf("final MC energy after %d iter -- %f\n",tsim,debugen);

	vnlist(p,box); // update neighbourlist
	printf("moving on from neighlist\n");

	// at the end we (may) need to update the surf points to the fund points and reset forces to zero
}




void genSurf(FILE *fp,struct PARAINPUT *p, struct SYSTEM *box)
{
	// subroutine generates uniformly distributed points on surface of ellipsoid
	// main parameters are number of points, and packing fraction on surface
	// take the ellipsoid semi axes a>=b>=c (a=b=c implies sphere)

	int i,j;
	double curr[4];
	double rX,rY,rZ,r,pkeep,random;
	int atomdone,atomnotdone;

	double spam = 0.33333*(pow(p->ellai*p->ellbi,1.6) + pow(p->ellai*p->ellci,1.6) + pow(p->ellbi*p->ellci,1.6));
	double surf = 4.0*M_PI*pow(spam,1.0/1.6);
	double avesep = 2.0*pow(p->surfPhi*4.0*surf/(M_PI*p->nSurfBasicPoints),0.5); // N*pi*r^2/surf = phi (sep = 2*r)
	for(i=0;i<p->nSurfBasicPoints;i++)
	{
		atomdone=0;
		while(atomdone==0)
		{

			curr[0] = gaussVar(0,1,&(*p));
			curr[1] = gaussVar(0,1,&(*p));
			curr[2] = gaussVar(0,1,&(*p));
			curr[3] = sqrt(curr[0]*curr[0] + curr[1]*curr[1] + curr[2]*curr[2]);
			curr[0] /= curr[3];
			curr[1] /= curr[3];
			curr[2] /= curr[3];
			atomnotdone=0;
			for(j=0;j<i;j++)
			{
				rX = p->ella*curr[0] - box->surfPointx[j]; // transform to ellipsoid position and check separation
				rY = p->ellb*curr[1] - box->surfPointy[j];
				rZ = p->ellc*curr[2] - box->surfPointz[j];


				r=rX*rX+rY*rY+rZ*rZ;
				if(r<sqr(0.5*avesep)) // too close
				{
					atomnotdone=1;
				}
			}


			// NOTE: now do the ellipsoid scaling and discard point with probability
			pkeep = pow(p->ella*p->ellc*curr[1],2.0) + pow(p->ella*p->ellb*curr[2],2.0) + pow(p->ellb*p->ellc*curr[0],2.0);
			pkeep = sqrt(pkeep);
			pkeep = pkeep/(p->ella*p->ellb); // max when a and b are the largest axes
			random=gsl_rng_uniform(p->gsl_r);
			if(random>pkeep) // discard point
			{
				atomnotdone=1;
			}


			atomdone=1-atomnotdone;

			box->surfFundx[i] = p->ella*curr[0];
			box->surfFundy[i] = p->ellb*curr[1];
			box->surfFundz[i] = p->ellc*curr[2];


		}

		box->surfPointx[i] = box->surfFundx[i];
		box->surfPointy[i] = box->surfFundy[i];
		box->surfPointz[i] = box->surfFundz[i];




		// force reset before next integration

		box->surffx[i] = 0.0;
		box->surffy[i] = 0.0;
		box->surffz[i] = 0.0;



	}

	// remake neighbourlist
	box->maxOffEll = 0.25*avesep;
// 	// 		printf("surf %f %f %f -- fund %f %f %f\n",spamx,spamy,spamz,fundx,fundy,fundz);
// // 		box->surfPointx[i] = box->surfFundx[i];
// // 		box->surfPointy[i] = box->surfFundy[i];
// // 		box->surfPointz[i] = box->surfFundz[i];


}

void activateSurf(struct PARAINPUT *p,struct SYSTEM *box)
{
	// subroutine to check triangle areas for all surf points and activate according to size

	int i,j,ii;
	double v1x,v1y,v1z,v2x,v2y,v2z,cross_vecx,cross_vecy,cross_vecz,tri_arr,max_tri_arr;
	double surfplane[3];
	double surfplanenorm,delx,dely,delz,spamdist;
	int novlap;


	double spam = 0.33333*(pow(p->ellai*p->ellbi,1.6) + pow(p->ellai*p->ellci,1.6) + pow(p->ellbi*p->ellci,1.6));
	double surf = 4.0*M_PI*pow(spam,1.0/1.6);
	double avesep = 2.0*pow(p->surfPhi*4.0*surf/(M_PI*p->nSurfBasicPoints),0.5); // N*pi*r^2/surf = phi (sep = 2*r)



	// all that follows is else
	int active_accum = p->nSurfBasicPoints;

	for(i=0;i<p->nSurfBasicPoints;i++)
		box->surfActive[i] = 1;

	for(i=p->nSurfBasicPoints;i<p->nSurfPoints;i++)
		box->surfActive[i]=0;

	max_tri_arr = 0.0;
	for(ii=0;ii<p->nSurfCycPoints;ii++)
	{
		i = p->nSurfBasicPoints + ii;
		// check each triangle
		v1x = box->surfPointx[box->surfcycpt[ii][1]] - box->surfPointx[box->surfcycpt[ii][0]];
		v1y = box->surfPointy[box->surfcycpt[ii][1]] - box->surfPointy[box->surfcycpt[ii][0]];
		v1z = box->surfPointz[box->surfcycpt[ii][1]] - box->surfPointz[box->surfcycpt[ii][0]];

		v2x = box->surfPointx[box->surfcycpt[ii][2]] - box->surfPointx[box->surfcycpt[ii][0]];
		v2y = box->surfPointy[box->surfcycpt[ii][2]] - box->surfPointy[box->surfcycpt[ii][0]];
		v2z = box->surfPointz[box->surfcycpt[ii][2]] - box->surfPointz[box->surfcycpt[ii][0]];

		cross_vecx = v1y*v2z - v2y*v1z;
		cross_vecy = v1z*v2x - v1x*v2z;
		cross_vecz = v1x*v2y - v2x*v1y;
// 		printf("tr %d %f %f %f -- tr %d %f %f %f -- tr %d %f %f %f\n", \
		box->surfcycpt[ii][0],box->surfPointx[box->surfcycpt[ii][0]],box->surfPointy[box->surfcycpt[ii][0]],box->surfPointz[box->surfcycpt[ii][0]], \
		box->surfcycpt[ii][1],box->surfPointx[box->surfcycpt[ii][1]],box->surfPointy[box->surfcycpt[ii][1]],box->surfPointz[box->surfcycpt[ii][1]], \
		box->surfcycpt[ii][2],box->surfPointx[box->surfcycpt[ii][2]],box->surfPointy[box->surfcycpt[ii][2]],box->surfPointz[box->surfcycpt[ii][2]]);


		tri_arr = 0.5*sqrt(cross_vecx*cross_vecx + cross_vecy*cross_vecy + cross_vecz*cross_vecz);
		if(tri_arr > max_tri_arr)
			max_tri_arr = tri_arr;
		if(tri_arr > 1.75*M_PI*0.25*avesep*avesep) // 3/2 pi * r^2
		{


			box->surfActive[i] = 1;
			active_accum += 1;



			// place surfpointX,Y,Z based on fund values

			// first we place the surfpoint outside the surf fund along the normal
			surfplane[0] = 2.0*box->surfFundx[i]/(p->ella*p->ella);
			surfplane[1] = 2.0*box->surfFundy[i]/(p->ellb*p->ellb);
			surfplane[2] = 2.0*box->surfFundz[i]/(p->ellc*p->ellc);
			surfplanenorm = sqrt(surfplane[0]*surfplane[0]+surfplane[1]*surfplane[1]+surfplane[2]*surfplane[2]);

			surfplane[0] /= surfplanenorm;
			surfplane[1] /= surfplanenorm;
			surfplane[2] /= surfplanenorm;

			box->surfPointx[i] = (box->surfPointx[box->surfcycpt[ii][0]] + box->surfPointx[box->surfcycpt[ii][1]] + box->surfPointx[box->surfcycpt[ii][2]])/3.0;
			box->surfPointy[i] = (box->surfPointy[box->surfcycpt[ii][0]] + box->surfPointy[box->surfcycpt[ii][1]] + box->surfPointy[box->surfcycpt[ii][2]])/3.0;
			box->surfPointz[i] = (box->surfPointz[box->surfcycpt[ii][0]] + box->surfPointz[box->surfcycpt[ii][1]] + box->surfPointz[box->surfcycpt[ii][2]])/3.0;



			// place surfpoints such that the overlaps with patches are minimised.
			// check for overlaps with internal entities and push out along normal
			novlap=1;
			while(novlap>0)
			{
				novlap=0;
				for(j=0;j<p->nAto;j++)
				{
					delx = box->surfPointx[i] - box->X[j];
					dely = box->surfPointy[i] - box->Y[j];
					delz = box->surfPointz[i] - box->Z[j];

					spamdist = delx*delx + dely*dely + delz*delz;
					if(sqrt(spamdist) < 1.2*(0.5*avesep + box->radius[j]))
					{
						novlap +=1;
						break;
					}
				}
				if(novlap==1)
				{
					box->surfPointx[i] += 0.25*surfplane[0]*avesep;
					box->surfPointy[i] += 0.25*surfplane[1]*avesep;
					box->surfPointz[i] += 0.25*surfplane[2]*avesep;

					// dont move any chrom positions while activating surfPoints

				}
			}

		}
	}
	printf("surf activation -- %d/%d - areas (prev,curr,std) %f %f %f -- max %f\n",active_accum,p->nSurfPoints,box->prevArea,box->currArea,box->stdArea,max_tri_arr);
	box->activeAccum = active_accum;
}


void findGrid(struct PARAINPUT *p, struct SYSTEM *box, int isrestart)
{
	// subroutine to assign a rectangular grid box to each surfFund point
	int i,j;
	double boxLx=2.0*(p->ella+2);
	double boxLy=2.0*(p->ellb+2);
	double boxLz=2.0*(p->ellc+2);
	double boxcentx,boxcenty,boxcentz;

	double surfplane[3],rotmat[9],surfdisp[3];
	double surfplanenorm,costheta,sintheta,u1,u2;
	double delx,dely,delz,spamx,spamy,spamdist;
	int novlap;


	double spam = 0.33333*(pow(p->ella*p->ellb,1.6) + pow(p->ella*p->ellc,1.6) + pow(p->ellb*p->ellc,1.6));
	double surf = 4.0*M_PI*pow(spam,1.0/1.6);
	double avesep = 2.0*pow(p->surfPhi*4.0*surf/(M_PI*p->nSurfBasicPoints),0.5); // N*pi*r^2/surf = phi (sep = 2*r)

	for(i=0;i<p->nSurfPoints;i++)
	{
		// find the grid box of these surfPointx

		box->igridx[i] = (int) ((box->surfFundx[i] - (-p->ella-2))/boxLx*p->nGrid);
		box->igridy[i] = (int) ((box->surfFundy[i] - (-p->ellb-2))/boxLy*p->nGrid);
		box->igridz[i] = (int) ((box->surfFundz[i] - (-p->ellc-2))/boxLz*p->nGrid);

		// find positions wrt centre of box
		// first find box centre
		boxcentx = -p->ella-2 + (box->igridx[i]+0.5)*boxLx/(1.0*p->nGrid); // xmin + (i+0.5)*Lx/nx (Lx/nx=dx -- dx is box size)
		boxcenty = -p->ellb-2 + (box->igridy[i]+0.5)*boxLy/(1.0*p->nGrid); // xmin + (i+0.5)*Lx/nx (Lx/nx=dx)
		boxcentz = -p->ellc-2 + (box->igridz[i]+0.5)*boxLz/(1.0*p->nGrid); // xmin + (i+0.5)*Lx/nx (Lx/nx=dx)

		// find distance from box centre

		box->centSurfx[i] = (box->surfFundx[i] - boxcentx)*p->nGrid/boxLx; // distance from centre as fraction of box length
		box->centSurfy[i] = (box->surfFundy[i] - boxcenty)*p->nGrid/boxLy; // distance from centre as fraction of box length
		box->centSurfz[i] = (box->surfFundz[i] - boxcentz)*p->nGrid/boxLz; // distance from centre as fraction of box length

		while(fabs(box->centSurfx[i]) > 0.5)
		{
			printf("old !error centering surf Fund X %d %2.12f %2.12f %2.12f %f\n",i,box->centSurfx[i],box->centSurfy[i],box->centSurfz[i],p->nGrid/boxLx);
			printf("%d %f %f %f -- box %f %f %f -- pt %f %f %f\n",i,box->surfFundx[i],box->surfFundy[i],box->surfFundz[i], \
			boxcentx,boxcenty,boxcentz,box->surfPointx[i],box->surfPointy[i],box->surfPointz[i]);
			if(box->centSurfx[i]>0.5)
				box->surfFundx[i] -= 0.0001;
			if(box->centSurfx[i]<-0.5)
				box->surfFundx[i] += 0.0001;
			box->centSurfx[i] = (box->surfFundx[i] - boxcentx)*p->nGrid/boxLx; // distance from centre as fraction of box length

			printf("New!! centering surf Fund %d %2.12f %2.12f %2.12f %f\n",i,box->centSurfx[i],box->centSurfy[i],box->centSurfz[i],p->nGrid/boxLx);
// 			printf("%d %f %f %f -- box %f %f %f -- pt %f %f %f\n",i,box->surfFundx[i],box->surfFundy[i],box->surfFundz[i], \
			boxcentx,boxcenty,boxcentz,box->surfPointx[i],box->surfPointy[i],box->surfPointz[i]);
		}

		while(fabs(box->centSurfy[i]) > 0.5)
		{
			printf("old !error centering surf Fund Y %d %2.12f %2.12f %2.12f %f\n",i,box->centSurfx[i],box->centSurfy[i],box->centSurfz[i],p->nGrid/boxLx);
			printf("%d %f %f %f -- box %f %f %f -- pt %f %f %f\n",i,box->surfFundx[i],box->surfFundy[i],box->surfFundz[i], \
			boxcentx,boxcenty,boxcentz,box->surfPointx[i],box->surfPointy[i],box->surfPointz[i]);
			if(box->centSurfy[i]>0.5)
				box->surfFundy[i] -= 0.0001;
			if(box->centSurfy[i]<-0.5)
				box->surfFundy[i] += 0.0001;
			box->centSurfy[i] = (box->surfFundy[i] - boxcenty)*p->nGrid/boxLx; // distance from centre as fraction of box length

			printf("New!! centering surf Fund %d %2.12f %2.12f %2.12f %f\n",i,box->centSurfx[i],box->centSurfy[i],box->centSurfz[i],p->nGrid/boxLx);
// 			printf("%d %f %f %f -- box %f %f %f -- pt %f %f %f\n",i,box->surfFundx[i],box->surfFundy[i],box->surfFundz[i], \
			boxcentx,boxcenty,boxcentz,box->surfPointx[i],box->surfPointy[i],box->surfPointz[i]);
		}

		while(fabs(box->centSurfz[i]) > 0.5)
		{
			printf("old !error centering surf Fund Z  %d %2.12f %2.12f %2.12f %f\n",i,box->centSurfx[i],box->centSurfy[i],box->centSurfz[i],p->nGrid/boxLx);
			printf("%d %f %f %f -- box %f %f %f -- pt %f %f %f\n",i,box->surfFundx[i],box->surfFundy[i],box->surfFundz[i], \
			boxcentx,boxcenty,boxcentz,box->surfPointx[i],box->surfPointy[i],box->surfPointz[i]);
			if(box->centSurfz[i]>0.5)
				box->surfFundz[i] -= 0.0001;
			if(box->centSurfz[i]<-0.5)
				box->surfFundz[i] += 0.0001;
			box->centSurfz[i] = (box->surfFundz[i] - boxcentz)*p->nGrid/boxLx; // distance from centre as fraction of box length

			printf("New!! centering surf Fund %d %2.12f %2.12f %2.12f %f\n",i,box->centSurfx[i],box->centSurfy[i],box->centSurfz[i],p->nGrid/boxLx);
// 			printf("%d %f %f %f -- box %f %f %f -- pt %f %f %f\n",i,box->surfFundx[i],box->surfFundy[i],box->surfFundz[i], \
			boxcentx,boxcenty,boxcentz,box->surfPointx[i],box->surfPointy[i],box->surfPointz[i]);
		}

// 			printf("%d %f %f %f -- box %f %f %f -- pt %f %f %f\n",i,box->surfFundx[i],box->surfFundy[i],box->surfFundz[i], \
// 			boxcentx,boxcenty,boxcentz,box->surfPointx[i],box->surfPointy[i],box->surfPointz[i]);

		// force reset before next integration

		box->surffx[i] = 0.0;
		box->surffy[i] = 0.0;
		box->surffz[i] = 0.0;




	}
	if(isrestart==0)
	{
		for(i=0;i<p->nSurfPoints;i++)
		{
			if(i < p->nSurfBasicPoints)
				box->surfActive[i]=1;
			else
				box->surfActive[i]=0;
			/// naive surfpoint placement


			// first we place the surfpoint outside the surf fund along the normal
			surfplane[0] = 2.0*box->surfFundx[i]/(p->ella*p->ella);
			surfplane[1] = 2.0*box->surfFundy[i]/(p->ellb*p->ellb);
			surfplane[2] = 2.0*box->surfFundz[i]/(p->ellc*p->ellc);
			surfplanenorm = sqrt(surfplane[0]*surfplane[0]+surfplane[1]*surfplane[1]+surfplane[2]*surfplane[2]);

			surfplane[0] /= surfplanenorm;
			surfplane[1] /= surfplanenorm;
			surfplane[2] /= surfplanenorm;

			box->surfPointx[i] = box->surfFundx[i] + 1.5*surfplane[0]*avesep;
			box->surfPointy[i] = box->surfFundy[i] + 1.5*surfplane[1]*avesep;
			box->surfPointz[i] = box->surfFundz[i] + 1.5*surfplane[2]*avesep;
		}



		// place surfpoints such that the overlaps with patches are minimised.
		// check for overlaps with internal entities and push out along normal
		novlap=1;
		while(novlap>0)
		{
			activateSurf(p,box); // check if any need to be activated
			for(i=0;i<p->nSurfPoints;i++)
			{
				surfplane[0] = 2.0*box->surfFundx[i]/(p->ella*p->ella);
				surfplane[1] = 2.0*box->surfFundy[i]/(p->ellb*p->ellb);
				surfplane[2] = 2.0*box->surfFundz[i]/(p->ellc*p->ellc);
				surfplanenorm = sqrt(surfplane[0]*surfplane[0]+surfplane[1]*surfplane[1]+surfplane[2]*surfplane[2]);

				surfplane[0] /= surfplanenorm;
				surfplane[1] /= surfplanenorm;
				surfplane[2] /= surfplanenorm;


				novlap=0;
				for(j=0;j<p->nAto;j++)
				{
					delx = box->surfPointx[i] - box->X[j];
					dely = box->surfPointy[i] - box->Y[j];
					delz = box->surfPointz[i] - box->Z[j];

					spamdist = delx*delx + dely*dely + delz*delz;
					if(sqrt(spamdist) < 1.5*(0.5*avesep + box->radius[j]))
					{
						novlap +=1;
						break;
					}
				}
				if(novlap==1)
				{
					box->surfPointx[i] += 0.75*surfplane[0]*avesep;
					box->surfPointy[i] += 0.75*surfplane[1]*avesep;
					box->surfPointz[i] += 0.75*surfplane[2]*avesep;

					if(box->type[j] == 0) // dont move chrom centroids (will modify IPD adherence)
					{
						box->X[j] -= 0.75*surfplane[0]*avesep;
						box->Y[j] -= 0.75*surfplane[1]*avesep;
						box->Z[j] -= 0.75*surfplane[2]*avesep;
					}
				}
			}




		}
	}

}



void scaleSurf(struct PARAINPUT *p, struct SYSTEM *box)
{
	// subroutine to find the scale surfFund positions

	int i,j;
	double boxLx=2.0*(p->ella+2);
	double boxLy=2.0*(p->ellb+2);
	double boxLz=2.0*(p->ellc+2);

	for(i=0;i<p->nSurfPoints;i++)
	{
		box->oldsurfFundx[i] = box->surfFundx[i];
		box->oldsurfFundy[i] = box->surfFundy[i];
		box->oldsurfFundz[i] = box->surfFundz[i];
		box->surfFundx[i] = -p->ella-2 + (box->igridx[i]+0.5)*boxLx/(1.0*p->nGrid) + box->centSurfx[i]*boxLx/(1.0*p->nGrid);
		box->surfFundy[i] = -p->ellb-2 + (box->igridy[i]+0.5)*boxLy/(1.0*p->nGrid) + box->centSurfy[i]*boxLy/(1.0*p->nGrid);
		box->surfFundz[i] = -p->ellc-2 + (box->igridz[i]+0.5)*boxLz/(1.0*p->nGrid) + box->centSurfz[i]*boxLz/(1.0*p->nGrid);

	}

	// need to move the surfpoints accordingly :: NOTE: Only when using a diverging potential
}





void updateGeom(struct PARAINPUT *p,struct SYSTEM *box,double currsig0x, double currsig0z)
{
    // NOTE: subroutine to update the geometry based on external stress, delta stress, membrane elasticity (surfSpringSelf), timescale (surfDiff*nSurfPoints inverse)

    double velx,vely,velz;
    double oldpx,oldpy,oldpz;
	double spam;

    oldpx = p->ella;
    oldpy = p->ellb;
    oldpz = p->ellc;


    // calculate velocity

    velx = currsig0x*p->surftauinv/p->surfEta - (p->surfSpringSelf/p->surfEta)*p->ella;
    velz = currsig0z*p->surftauinv/p->surfEta - (p->surfSpringSelf/p->surfEta)*p->ellc;



    // update extensions based on velocity using finite difference update

    p->ella = p->ella + p->dt*velx;
    p->ellc = p->ellc + p->dt*velz;
    p->ellb = oldpx*oldpy*oldpz/(p->ella*p->ellc);



    // rescale the surfFund positions for the new ellipsoid geometry
    scaleSurf(p,box);

	spam = 0.33333*(pow(p->ella*p->ellb,1.6) + pow(p->ella*p->ellc,1.6) + pow(p->ellb*p->ellc,1.6));
	box->currArea = 4.0*M_PI*pow(spam,1.0/1.6);

	if(fabs(box->currArea - box->prevArea) > p->d_ar_thresh*box->stdArea)
	{
		printf("triggered cond old std new %f %f %f -- thresh %f - real %f\n",box->prevArea,box->stdArea,box->currArea,p->d_ar_thresh,p->d_ar_thresh*box->stdArea);
		box->prevArea = box->currArea; // update the reference value
		activateSurf(p,box);; // need to update the activation states


		printf("mod areas %f %f %f -- thresh %f - real %f\n",box->prevArea,box->stdArea,box->currArea,p->d_ar_thresh,p->d_ar_thresh*box->stdArea);
	}
// 	else


}


