double gauss_var_AT(double mu,double sig,struct PARAINPUT *p)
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


int init_vel(struct PARAINPUT *p,struct SYSTEM *box)
{
    int i;
    double vxcom=0.0, vycom=0.0,vzcom=0.0;
    double sig=sqrt(p->tem);
    for(i=0;i<p->nAto;i++)
    {
        box->vx[i]=gauss_var_AT(0,sig,&(*p)); ///box->mass[i]; // init momentum and get vel
        box->vy[i]=gauss_var_AT(0,sig,&(*p)); ///box->mass[i];
        box->vz[i]=gauss_var_AT(0,sig,&(*p)); ///box->mass[i];
        vxcom+=box->vx[i];
        vycom+=box->vy[i];
        vzcom+=box->vz[i];
    }
    
    for(i=0;i<p->nAto;i++)
    {
        box->vx[i]-=vxcom/p->nAto;
        box->vy[i]-=vycom/p->nAto;
        box->vz[i]-=vzcom/p->nAto;
    }
    
    box->KE = 0.0; // reset for call on this time step
    for(i=0;i<p->nAto;i++)
    {
        box->KE += 0.5*(box->vx[i]*box->vx[i] + box->vy[i]*box->vy[i] + box->vz[i]*box->vz[i]);
    }
    box->T_meas=box->KE*2.0/(3.0*p->nAto); // actually the measured temp
	printf("last norm for vel %f %f and %d atoms\n",box->T_meas,p->tem,p->nAto);
    for(i=0;i<p->nAto;i++)
    {
        box->vx[i]/=sqrt(box->T_meas/p->tem);
        box->vy[i]/=sqrt(box->T_meas/p->tem);
		box->vz[i]/=sqrt(box->T_meas/p->tem);
		
    }
    printf("initialised velocities\n");
}


// this subroutine integrates the raw positions of the chromosomes, the orientation of the chromosomes and then positions of patches in global coordinate frame

void updateTrial(struct SYSTEM *box, struct PARAINPUT *p,int chainflag)
{
	int ch,i,n1,ii,j,jj;
	double diffX,diffY,diffZ,rij,rijsq,r0,rgori;
    double qdot[4];
    double spamaxis[3];
    double rotpatch[3];
	double rotpatchnorm;
	double spamwx,spamwy,spamwz;
	double quatnorm;
    double actnorm;

    if(chainflag==1)
        printf("attempting with new dt %d %f\n",chainflag,p->dt);
	for(i=0;i<p->nAto;i++)
	{
       
// 		else // chromosome random forces
			
        // old vectors are unit vectors (Gaussian noise vectors need not be)


        if(box->type[i]==0)  // bead random forces
		{
			box->fRx[i] = sqrt(2.0*p->thermostatFact*p->tem*p->dt/(6.0*M_PI*p->gamma*box->radius[i]))*box->rgx[i];
			box->fRy[i] = sqrt(2.0*p->thermostatFact*p->tem*p->dt/(6.0*M_PI*p->gamma*box->radius[i]))*box->rgy[i];
			box->fRz[i] = sqrt(2.0*p->thermostatFact*p->tem*p->dt/(6.0*M_PI*p->gamma*box->radius[i]))*box->rgz[i];

		}
		else // chromosome random forces
		{
			box->fRx[i] = sqrt(2.0*p->tem*p->dt/(6.0*M_PI*p->gamma*box->radius[i]))*box->rgx[i];
			box->fRy[i] = sqrt(2.0*p->tem*p->dt/(6.0*M_PI*p->gamma*box->radius[i]))*box->rgy[i];
			box->fRz[i] = sqrt(2.0*p->tem*p->dt/(6.0*M_PI*p->gamma*box->radius[i]))*box->rgz[i];
		}
        box->actx[i] = box->oldactx[i] + sqrt(2.0*p->dt/p->taup)*(box->oldacty[i]*box->argz[i] - box->oldactz[i]*box->argy[i]);
        box->acty[i] = box->oldacty[i] + sqrt(2.0*p->dt/p->taup)*(box->oldactz[i]*box->argx[i] - box->oldactx[i]*box->argz[i]);
        box->actz[i] = box->oldactz[i] + sqrt(2.0*p->dt/p->taup)*(box->oldactx[i]*box->argy[i] - box->oldacty[i]*box->argx[i]);

        if(box->actx[i]*box->actx[i] + box->acty[i]*box->acty[i] + box->actz[i]*box->actz[i] > 0.0)
        actnorm = sqrt(box->actx[i]*box->actx[i] + box->acty[i]*box->acty[i] + box->actz[i]*box->actz[i]);
        else
        actnorm = 1.0;

        // make sure these are unit vectors
        box->actx[i] /= actnorm;
        box->acty[i] /= actnorm;
        box->actz[i] /= actnorm;


		// bead positions and chromosome COMs
		box->trialX[i] = box->oldX[i] + (p->dt*box->fx[i])/(6.0*M_PI*p->gamma*box->radius[i])  + box->fRx[i] + p->dt*box->activity[i]*box->actx[i];
		box->trialY[i] = box->oldY[i] + (p->dt*box->fy[i])/(6.0*M_PI*p->gamma*box->radius[i])  + box->fRy[i] + p->dt*box->activity[i]*box->acty[i];
		box->trialZ[i] = box->oldZ[i] + (p->dt*box->fz[i])/(6.0*M_PI*p->gamma*box->radius[i])  + box->fRz[i] + p->dt*box->activity[i]*box->actz[i];
		
		
		
		
		
// 		// remaining half step update positions		
        
    }
    if(chainflag==1)
        printf("success disp with new dt %d %f\n",chainflag,p->dt);
     
    for(ii=0;ii<p->nChrom;ii++)
    {
        i=box->chromList[ii];
        // update trial angular velocities
        
        spamwx = box->torquex[i]/(6.0*M_PI*p->rotgamma*box->radius[i]); // plus some noise term for the Brownian rotation case
        spamwy = box->torquey[i]/(6.0*M_PI*p->rotgamma*box->radius[i]); //
        spamwz = box->torquez[i]/(6.0*M_PI*p->rotgamma*box->radius[i]);
        // get qdot from angular velocities in global reference frame
        findQDotG(box->oldqx[i],box->oldqy[i],box->oldqz[i],box->oldqw[i],spamwx,spamwy,spamwz,qdot);
        // update the quaternions
        box->trialqx[i] = box->oldqx[i] + p->dt*qdot[0];
        box->trialqy[i] = box->oldqy[i] + p->dt*qdot[1];
        box->trialqz[i] = box->oldqz[i] + p->dt*qdot[2];
        box->trialqw[i] = box->oldqw[i] + p->dt*qdot[3];
        quatnorm = sqrt(box->trialqx[i]*box->trialqx[i] + box->trialqy[i]*box->trialqy[i] + box->trialqz[i]*box->trialqz[i] + box->trialqw[i]*box->trialqw[i]);
		
		box->trialqx[i] /= quatnorm;
		box->trialqy[i] /= quatnorm;
		box->trialqz[i] /= quatnorm;
		box->trialqw[i] /= quatnorm;
		
        // generate trial positions of patches by rotation with trial quaternion (remember to add trialCOM and radius)
        
		
        box->cosRotAngle[i] = findAxesQuat(box->trialqx[i],box->trialqy[i],box->trialqz[i],box->trialqw[i],spamaxis);
        
        box->axisx[i] = spamaxis[0];
        box->axisy[i] = spamaxis[1];
        box->axisz[i] = spamaxis[2];
        // once trial axis and angle are identified, find each patch pos and rotate to generate trialpatchpos
        for(j=1;j<=box->patchList[ii][0];j++)
        {
			jj = box->patchList[ii][j];
            rotate(box->patchposx[ii][j],box->patchposy[ii][j],box->patchposz[ii][j],box->axisx[i],box->axisy[i],box->axisz[i],box->cosRotAngle[i],rotpatch);
			// find rotpatch norm and renormalise to one
			rotpatchnorm=sqrt(rotpatch[0]*rotpatch[0] + rotpatch[1]*rotpatch[1] + rotpatch[2]*rotpatch[2]);
			box->trialGpatchposx[ii][j] = box->trialX[i] + box->radius[i]*rotpatch[0]/rotpatchnorm; // position of patches
			box->trialGpatchposy[ii][j] = box->trialY[i] + box->radius[i]*rotpatch[1]/rotpatchnorm;
			box->trialGpatchposz[ii][j] = box->trialZ[i] + box->radius[i]*rotpatch[2]/rotpatchnorm;
			
        }
    }
    if(chainflag==1)
        printf("success rot with new dt %d %f\n",chainflag,p->dt);
    // generate trial positions of all beads, COM chromosomes and Gpatchpositions
    
}

int checkStretch(struct SYSTEM *box, struct PARAINPUT *p)
{
    
    // subroutine to check stretching for the new positions
    // we use updated trial patch positions obtained after translation and rotation steps
    // cycle through 
    
    
	int chainflag,ch,i,n1,ii,j,jj;
	chainflag=0;
	double diffX,diffY,diffZ,rij,rijsq,r0;
    
    for(ii=0;ii<p->nChrom;ii++)
    {
        i = box->chromList[ii];
        for(jj=1;jj<=box->patchList[ii][0];jj++)
        {
			
            j = box->patchList[ii][jj]; // which bead
            // distance of bead from the respective global patch position
            diffX = box->trialX[j] - box->trialGpatchposx[ii][jj];
            diffY = box->trialY[j] - box->trialGpatchposy[ii][jj];
            diffZ = box->trialZ[j] - box->trialGpatchposz[ii][jj];
            
            rijsq=diffX*diffX+diffY*diffY+diffZ*diffZ;
            if(rijsq > 0.0)
            rij=sqrt(rijsq);
            else
            rij = 0.0;
			
            r0 = 3.0*(box->radius[i] + box->radius[j]);

            if(rij >= r0)
            {
                printf("%d %d -- %d %d (points %d) sep %2.12f %2.12f -- restoring?? %f\n",ii,i,jj,j,box->patchPointer[ii][jj],rij,r0,box->fx[j]*diffX + box->fy[j]*diffY + box->fz[j]*diffZ);
                printf("%2.12f %2.12f %2.12f -- %2.12f %2.12f %2.12f \n",box->fRx[j],box->fRy[j],box->fRz[j],box->activity[j]*box->actx[j],box->activity[j]*box->acty[j],box->activity[j]*box->actz[j]);

                chainflag=1; // extension beyond limits
                
            }
            
        }
    }

	
	return chainflag;
}

void integrateLangevinEM(struct SYSTEM *box,struct PARAINPUT *p)
{
    
    int i,j,ii,lcount;
    double displacesq;
    double rgx,rgy,rgz;
    double rgori;
	
	double diffX,diffY,diffZ,rijsq,rij,r0;
	int chainflag,n1,ch,oldchain;
    box->maxdispsq=0.0;

	p->dt = p->origdt; // reset timestep
	for(i=0;i<p->nAto;i++)
	{
	
		// noise direction for this step
		box->printflag[i] = box->type[i];
		box->rgx[i] = gauss_var_AT(0,1,&(*p));
		box->rgy[i] = gauss_var_AT(0,1,&(*p));
		box->rgz[i] = gauss_var_AT(0,1,&(*p));

        // rotational noise for active forces

        box->argx[i] = gauss_var_AT(0,1,&(*p));
		box->argy[i] = gauss_var_AT(0,1,&(*p));
		box->argz[i] = gauss_var_AT(0,1,&(*p));
		
        // NOTE: later set rotational noise for torque equation
		
	}
	oldchain=0;
	updateTrial(&(*box),&(*p),0); //generate first trial position
	chainflag=checkStretch(&(*box),&(*p)); // check if all is gut
	while(chainflag==1) // keep redoing the timestep till the chainflag thing comes zero
	{
        printf("stretched bond!! -- %2.12f\n",p->dt);
		p->dt = p->dt*0.01;
		updateTrial(&(*box),&(*p),1); // get trial positions for current timestep value
        oldchain = chainflag;
		chainflag=checkStretch(&(*box),&(*p));
		printf("resolved?? %d\n",chainflag);
        if(p->dt < 0.0000000000000001 && chainflag ==1) // 0.0000000000000001
        {
            printf("exit\n");
		exit(0);
        }
	}
	// if no bond stretched beyond limit	
	if(chainflag==0)
	{
		for(i=0;i<p->nAto;i++)
		{
			box->X[i] = box->trialX[i];
			box->Y[i] = box->trialY[i];
			box->Z[i] = box->trialZ[i];
			
			box->vx[i] = (box->X[i] - box->oldX[i])/p->dt;
			box->vy[i] = (box->Y[i] - box->oldY[i])/p->dt;
			box->vz[i] = (box->Z[i] - box->oldZ[i])/p->dt;
			
			box->oldX[i] = box->X[i];
			box->oldY[i] = box->Y[i];
			box->oldZ[i] = box->Z[i];

            box->oldactx[i] = box->actx[i];
            box->oldacty[i] = box->acty[i];
            box->oldactz[i] = box->actz[i];
		}

		// update rotated patch positions on each chromosome 
		for(ii=0;ii<p->nChrom;ii++)
		{
			i=box->chromList[ii];
			box->qx[i] = box->trialqx[i]; // NOTE: redundant to put here but ensures we do not updated quaternions for patches
			box->qy[i] = box->trialqy[i];
			box->qz[i] = box->trialqz[i];
			box->qw[i] = box->trialqw[i];
			
			box->oldqx[i] = box->qx[i];
			box->oldqy[i] = box->qy[i];
			box->oldqz[i] = box->qz[i];
			box->oldqw[i] = box->qw[i];
			for(j=1;j<=box->patchList[ii][0];j++)
			{
				box->Gpatchposx[ii][j] = box->trialGpatchposx[ii][j];
				box->Gpatchposy[ii][j] = box->trialGpatchposy[ii][j];
				box->Gpatchposz[ii][j] = box->trialGpatchposz[ii][j];
			}
			
		}
		if(oldchain != chainflag)
            printf("successful update of all things\n");
    }
        
}


// void updateSurfTrial(struct SYSTEM *box,struct PARAINPUT *p,int chainflag)
// int checkSurfStretch(struct SYSTEM *box,struct PARAINPUT *p)


void integrateLangevinEMSurf(struct SYSTEM *box,struct PARAINPUT *p)
{
    // Subroutine to update the positions of the surface particles
    // we do Euler-Maruyama update of positions based on their net forces
    // generate the Brownian kicks and update position here

    double spam = 0.33333*(pow(p->ellai*p->ellbi,1.6) + pow(p->ellai*p->ellci,1.6) + pow(p->ellbi*p->ellci,1.6));
	double surf = 4.0*M_PI*pow(spam,1.0/1.6);
	double avesep = 2.0*pow(p->surfPhi*4.0*surf/(M_PI*p->nSurfBasicPoints),0.5);
    double halfsep = 0.5*avesep;
    double surfviscoterm = 6.0*M_PI*p->surftauinv*p->gamma*halfsep;

    int i,j,chainflag;
    double rgx,rgy,rgz;


//     // set surf rgx,rgy,rgz
//     //generate trial and check stretch

    p->dt = p->origdt;
    for(i=0;i<p->nSurfPoints;i++)
    {
        if(box->surfActive[i]==0)
            continue;
        // harmonic force with fundamental point
        rgx = gauss_var_AT(0,1,&(*p));
        rgy = gauss_var_AT(0,1,&(*p));
        rgz = gauss_var_AT(0,1,&(*p));
        // update is old + spring force + brownian noise

        // NOTE: Re-scale point motion to be lower than geometry motion


        // NOTE: dX/dt = fx*D/k_BT + sqrt(2D) G(0,1) = fx*(1/surfviscoterm) + sqrt(2 k_B T / surfviscoterm) G(0,1)

        box->surfPointx[i] = box->surfPointx[i] + p->dt*(box->surffx[i]/surfviscoterm + sqrt(2.0*p->tem/(surfviscoterm*p->dt))*rgx);
        box->surfPointy[i] = box->surfPointy[i] + p->dt*(box->surffy[i]/surfviscoterm + sqrt(2.0*p->tem/(surfviscoterm*p->dt))*rgy);
        box->surfPointz[i] = box->surfPointz[i] + p->dt*(box->surffz[i]/surfviscoterm + sqrt(2.0*p->tem/(surfviscoterm*p->dt))*rgz);
	}

}

