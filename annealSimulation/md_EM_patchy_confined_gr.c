#include<math.h>
#include<stdio.h>
#include<stdlib.h>
#include<string.h>
#include<ctype.h>
#include<limits.h>
#include<gsl/gsl_sf_legendre.h>
#include<gsl/gsl_math.h>
#include<gsl/gsl_sf_coupling.h>
#include<gsl/gsl_rng.h>

#define MAX(a,b)	((a)>(b))?(a):(b)
#define MIN(a,b)	((a)<(b))?(a):(b)
#define cube(x)	((x)*(x)*(x))
#define sqr(x)		((x)*(x))

#define SKIN 		1.2
#define minGrow	0.95
#define N 			624
#define minDist2	0.8
#define minPatchDist2	0.5
#define LINESIZE 1024
#define alat 1.675


#include "functions/Structures.h"
#include "functions/RigidBody.h"
#include "functions/FileInput.h"
#include "functions/AuxFileInput.h"
#include "functions/Surface_constrained.h"
#include "functions/Random.h"
#include "functions/Patchy_IntHertzSurfNorm.h"
#include "functions/Integrator_OABP_wTorque_gr.h"
#include "functions/Analysis.h"


static void validate_active_change(double current, double change, double final, const char *name)
{
	const double tol = 1e-12;
	if(!isfinite(current) || !isfinite(change) || !isfinite(final))
	{
		fprintf(stderr,"Invalid %s schedule: initial, change, and final must be finite\n",name);
		exit(EXIT_FAILURE);
	}
	if(fabs(final-current) <= tol)
	{
		if(fabs(change) > tol)
		{
			fprintf(stderr,"Invalid %s schedule: fixed value %g has nonzero change %g\n",name,final,change);
			exit(EXIT_FAILURE);
		}
		return;
	}
	if((final > current && change <= 0.0) || (final < current && change >= 0.0))
	{
		fprintf(stderr,"Invalid %s schedule: change %g points away from current %g toward final %g\n",name,change,current,final);
		exit(EXIT_FAILURE);
	}
}


static double advance_to_final(double current, double change, double final, const char *name)
{
	const double tol = 1e-12;
	if(fabs(final-current) <= tol)
		return final;
	validate_active_change(current,change,final,name);
	if(final > current)
		return fmin(current+change,final);
	return fmax(current+change,final);
}


static void apply_activity_scale(struct PARAINPUT *p, struct SYSTEM *box)
{
	int i;
	for(i=0;i<p->nAto;i++)
		box->activity[i] = box->activity_unscaled[i]*p->actscale;
}


static int completed_anneal_updates(const struct PARAINPUT *p, int next_step)
{
	int count=0,step;
	if(p->dewin<=0)
	{
		fprintf(stderr,"dellwin must be positive for restart schedule reconstruction\n");
		exit(EXIT_FAILURE);
	}
	/* Checkpoints are written before integrating next_step, so only updates
	 * performed at strictly earlier steps belong to the checkpoint state. */
	for(step=0;step<next_step && step<0.5*p->totRun;step+=p->dewin)
		if(step>=p->eqRun)
			count++;
	return count;
}


static void restore_schedule_state(struct PARAINPUT *p, int update_count)
{
	int update;
	p->tem = p->temi + p->dtem*update_count;
	p->surfSpringCross = p->surfSpringCrossi + p->dssc*update_count;
	p->sigdel = p->sigdeli + p->dsigdel*update_count;
	p->lamin_scale = p->lamin_scalei + p->dls*update_count;
	p->sigactdel = p->sigactdeli;
	p->actscale = p->actscalei;
	for(update=0;update<update_count;update++)
	{
		p->sigactdel = advance_to_final(p->sigactdel,p->dsigactdel,p->sigactdelf,"sigactdel");
		p->actscale = advance_to_final(p->actscale,p->dactscale,p->actscalef,"actscale");
	}
	p->sig0x = (p->ellai + p->dea*update_count)*(p->surfSpringSelf/p->surfEta)/(p->surftauinv/p->surfEta);
	p->sig0z = (p->ellci + p->dec*update_count)*(p->surfSpringSelf/p->surfEta)/(p->surftauinv/p->surfEta);
}


int main (int argc, char *argv[])
{
	if(argc!=5)
	{
		printf("Error: Launch %s <Para File> <Topo> <Int_Mat> <Output> %d \n", argv[0],argc);
		exit(1);
	}
	
	struct SYSTEM structbox;
	struct SYSTEM tmpbox;
	struct APPOGGIO app;
	struct PARAINPUT p;
	
	
	FILE *fpLog,*fpThermo,*fpRestart;
	// Reserve space for diagnostic suffixes after the run path and label.
	char filepart[PATH_MAX-96],filename[PATH_MAX],thermofilename[PATH_MAX],sffilename[PATH_MAX];
	
	int i,t=0,spampairs=0;
	int mdstart,annealcount=0;
	double rgx,rgtheta,rgz;




	
	fpLog=fopen(argv[1],"r");					// Input file (paraUS.dat)
	if(fpLog==NULL) 
	{
		printf("Error: %s not found!\n",argv[1]);
		exit(1);
	}
	readPara(fpLog,&p,&structbox);
	fclose(fpLog);
	validate_active_change(p.actscalei,p.dactscale,p.actscalef,"actscale");
	validate_active_change(p.sigactdeli,p.dsigactdel,p.sigactdelf,"sigactdel");
	inizialized(&p,&structbox,&tmpbox);
	
	printf("Done input file %s!\n",argv[1]);
	int path_length=snprintf(filepart,sizeof filepart,"%s/%s",argv[4],p.label);
	if(path_length<0 || (size_t)path_length>=sizeof filepart)
	{
		fprintf(stderr,"Simulation output path is too long: %s\n",argv[4]);
		return EXIT_FAILURE;
	}

	// Read the global constraints vector used for IPD output tracking.
	structbox.fpIPD=fopen("ConstraintsVector.dat","r");
	if(structbox.fpIPD==NULL)
	{
		printf("Error: ConstraintsVector.dat not found!\n");
		exit(1);
	}
	readExpectedMat(&p,&structbox);
	fclose(structbox.fpIPD);
	printf("read expected constraint vector\n");

	structbox.currsig0x=p.sig0x;
	structbox.currsig0y=p.sig0y;
	structbox.currsig0z=p.sig0z;
	// Fresh start branch: read topology, interactions, and pre-prepared surface files.
	if(p.initRead==0)
	{
		printf("going to genrand %d\n",p.seed);
		gsl_rng_set(p.gsl_r,p.seed);
		printf("first rand num %ld -- %f\n",gsl_rng_get(p.gsl_r),gsl_rng_uniform(p.gsl_r));

		fpLog=fopen(argv[2],"r");
		printf("initialisation\n");
		readTopo(fpLog,&p,&structbox);
		printf("read topo\n");
		fclose(fpLog);
		p.Rw = pow(3.0*p.nChrom/(4.0*M_PI*p.rho),0.3333);
		printf("done topo file %s!\n",argv[2]);
		mdstart=0.0;
		
		printf("reading interactions --%s\n",argv[3]);
		fpLog=fopen(argv[3],"r");
		spampairs=readIntMatrix(fpLog,&p,&structbox);
		printf("read interaction matrix! %d pairwise interactions specified\n",spampairs);
		fclose(fpLog);
		


		// read doubly refined
		sprintf(sffilename,"%s-finalfixedSurfFile_ea%g_eb%g_ec%g_%d.dat",filepart,p.ellai,p.ellbi,p.ellci,p.refineRounds);
		printf("opening %s\n",sffilename);
		fpLog=fopen(sffilename,"r");
		readSurf(fpLog,&p,&structbox);
		fclose(fpLog);

		// read cycles
		sprintf(sffilename,"%s-SurfCyc_ea%g_eb%g_ec%g_%d.dat",filepart,p.ellai,p.ellbi,p.ellci,p.refineRounds);
		printf("opening %s\n",sffilename);
		fpLog=fopen(sffilename,"r");
		readCyc(fpLog,&p,&structbox);
		fclose(fpLog);

		findGrid(&p,&structbox,0); // also places surfpoints outside surfFundx
		vnlist(&p,&structbox);


		sprintf(filename,"%s-surfPoints_%d.dat",filepart,mdstart);
		structbox.fpSurfPoints=fopen(filename,"w");
		writeSurfPoints(&p,&structbox,mdstart);
		fclose(structbox.fpSurfPoints);

		structbox.prevArea = structbox.stdArea;
		structbox.currArea = structbox.stdArea;




		printf("generated surface and identified grid!\n");

		sprintf(thermofilename,"%s-thermo.dat",filepart);
		fpThermo = fopen(thermofilename,"w");

		sprintf(filename,"%s-Constraints.dat",filepart);
		structbox.fpIPD = fopen(filename,"w");

		structbox.sigtheta = M_PI+atan(structbox.currsig0z/structbox.currsig0x) + 2.0*gsl_rng_uniform(p.gsl_r) - 1.0;
		printf("initial angle %f -- %f %f\n",structbox.sigtheta,structbox.currsig0z,structbox.currsig0x);
		
	}
	
	// Restart branch: recover RNG/config state and continue from checkpointed files.
	if(p.initRead ==1)
	{
		printf("we ready to deal with all this fancy stuff\n");


		printf("going to genrand RESTART  %d\n",p.seed);
		gsl_rng_set(p.gsl_r,p.seed);

		// NOTE: read RNG state here!!!
		sprintf(filename,"%s-RNGstart.dat",filepart);

		printf("rng restart %s\n",filename);
		structbox.fpRNG=fopen(filename,"rb");
		gsl_rng_fread(structbox.fpRNG,p.gsl_r);
		fclose(structbox.fpRNG);


		/// get config from restart file

		sprintf(filename,"%s-Restart.dat",filepart);
		printf("RESTART initialisation %s\n",filename);

		fpRestart=fopen(filename,"r");
		if(fpRestart==NULL || fscanf(fpRestart,"%d",&mdstart)!=1)
		{
			fprintf(stderr,"Error: could not read restart step from %s\n",filename);
			exit(EXIT_FAILURE);
		}
		annealcount=completed_anneal_updates(&p,mdstart);
		restore_schedule_state(&p,annealcount);
		rewind(fpRestart);
		mdstart=readSimRestart(fpRestart,&p,&structbox);
		fclose(fpRestart);

		printf("RESTART read config -- %d (completed anneal updates %d)\n",mdstart,annealcount);
		p.Rw = pow(3.0*p.nChrom/(4.0*M_PI*p.rho),0.3333);
		printf("RESTART done file %s!\n",filename);

		// read interactions
		printf("RESTART reading interactions --%s\n",argv[3]);
		fpLog=fopen(argv[3],"r");
		spampairs=readIntMatrix(fpLog,&p,&structbox);
		printf("RESTART read interaction matrix! %d pairwise interactions specified\n",spampairs);
		fclose(fpLog);

		printf("reading cycle first -- fund and point will be reassigned by read surfPoints\n");
		sprintf(sffilename,"%s-SurfCyc_ea%g_eb%g_ec%g_%d.dat",filepart,p.ellai,p.ellbi,p.ellci,p.refineRounds);
		fpLog=fopen(sffilename,"r");
		readCyc(fpLog,&p,&structbox);
		fclose(fpLog);

		printf("read cycle -- reading points\n");

		/// read surface points -- updates the fund positions
		sprintf(filename,"%s-surfPoints_%d.dat",filepart,mdstart);
		printf("reading surf from %s\n",filename);
		structbox.fpSurfPoints=fopen(filename,"r");
		i=readSurfPoints(&p,&structbox,mdstart);
		fclose(structbox.fpSurfPoints);

		printf("finding grid\n");
		findGrid(&p,&structbox,1); // make no modification to surfPoints -- just assign grids

		if(!i)
		{
			fprintf(stderr,"WARNING: legacy surface checkpoint has no cached neighbour graph; rebuilding it from checkpoint coordinates\n");
			vnlist(&p,&structbox);
		}

		printf("reading hic\n");
		/// read HiC
		sprintf(filename,"%s-HiCMat.dat",filepart);
		structbox.fpHiC=fopen(filename,"r");
		readCurrHiC(&p,&structbox);
		fclose(structbox.fpHiC);



		sprintf(thermofilename,"%s-thermo.dat",filepart);
		fpThermo = fopen(thermofilename,"a");

		sprintf(filename,"%s-Constraints.dat",filepart);
		structbox.fpIPD = fopen(filename,"a");
	}

	// Seed energies before entering the production loop.
	printf("doing first energy calculation\n");
	structbox.potEne=energyForce(&structbox,&p);			// Compute potential energy
    kinEnergy(&structbox,&p);
    structbox.totEne=structbox.potEne+structbox.KE;
	
	// later interactions are patch-wall and a hertzian/viscoelastic chromosome-chromosome interaction which can have COM and torque components
	// update positions based on force and orientation based on torque if any
	structbox.activeAccum = 0;
	structbox.osmoflag=0;

	// Fresh starts undergo the configured passive relaxation before activity is restored.
	double oldtem = p.tem;
	double oldsigactdel = p.sigactdel;
	if(p.initRead == 0)
	{
		printf("running %d passive initialization steps\n",p.passiveInitSteps);
		p.sigactdel = 0.001;
		p.tem = 0.0001;
		for(i=0;i<p.nAto;i++)
			structbox.activity[i] = 0.0;

		for(t=0;t<p.passiveInitSteps;t++)
		{
			// Update positions with chromosome activity disabled.
			integrateLangevinEM(&structbox,&p);
			integrateLangevinEMSurf(&structbox,&p);
			updateGeom(&p,&structbox,structbox.currsig0x,structbox.currsig0z);

			// Reset forces and torques, then update the measured energies.
			structbox.potEne=energyForce(&structbox,&p);
			kinEnergy(&structbox,&p);
			structbox.totEne=structbox.potEne+structbox.KE;

			// Update the fluctuating surface-stress direction and components.
			rgtheta = gauss_var_AT(0,1,&p);
			structbox.sigtheta = structbox.sigtheta + sqrt(2*p.dt/p.tau_theta)*rgtheta;
			rgx = gauss_var_AT(0,1,&p);
			rgz = gauss_var_AT(0,1,&p);
			structbox.currsig0x = structbox.currsig0x + p.surfrestore*p.dt*(p.sig0x - structbox.currsig0x) + sqrt(2.0*p.dt*p.sig0x*p.sigactdel)*cos(structbox.sigtheta) + sqrt(2.0*p.dt*p.sig0x*p.sigdel)*rgx;
			structbox.currsig0z = structbox.currsig0z + p.surfrestore*p.dt*(p.sig0z - structbox.currsig0z) + sqrt(2.0*p.dt*p.sig0z*p.sigactdel)*sin(structbox.sigtheta) + sqrt(2.0*p.dt*p.sig0z*p.sigdel)*rgz;
		}

		apply_activity_scale(&p,&structbox);
	}
	p.tem = oldtem;
	p.sigactdel = oldsigactdel;

	// Main production loop: diagnostics, dumps, restart snapshots, then one integration step.
	for(t=mdstart;t<p.totRun;t++)
    {
		if(t%p.thermo==0 || t==0)
		{
			printf("Step %d -- IMe %f PE %f chPE %f sfPE %f KE %f geom %f (%f) %f (%f) %f (%f) (angle) %f  \
			-- str %f %f restore %f %f act %f %f -- %f %f -- surfAct %d\n",t,structbox.IMEne/p.epsij_scale,structbox.potEne,structbox.chromPot, \
			structbox.surfPot,structbox.KE*2.0/(3.0*p.nAto),p.ella,p.ellai,p.ellb,p.ellbi,p.ellc,p.ellci, \
			structbox.sigtheta - atan(p.sig0z/p.sig0x),structbox.currsig0x,structbox.currsig0z,p.tau_theta*p.dt*(p.sig0x - structbox.currsig0x), \
			p.tau_theta*p.dt*(p.sig0z - structbox.currsig0z),cos(structbox.sigtheta - atan(p.sig0z/p.sig0x)), \
			sin(structbox.sigtheta - atan(p.sig0z/p.sig0x)),sqrt(2.0*p.dt*p.sig0x*p.sigdel),sqrt(2.0*p.dt*p.sig0x*p.sigactdel), \
			structbox.activeAccum);

			fprintf(fpThermo,"%d %f %f %f %f %f %f %f %f %f %d\n",t,structbox.IMEne/p.epsij_scale, \
			structbox.potEne,structbox.KE,p.ella,p.ellb,p.ellc,structbox.currsig0x,structbox.currsig0z,structbox.sigtheta,structbox.activeAccum);

			fflush(fpThermo);
		}
		if(t%p.dump==0 || t==0 || (t<p.dump && t%100 ==0))
		{
			sprintf(filename,"%s-Chromdump_%d.dat",filepart,t);
			printf("output file is %s\n",filename);
			structbox.fpLAMMPSdump=fopen(filename,"w");
			writeChromdump(&p,&structbox,&app,t);
			fclose(structbox.fpLAMMPSdump);

			sprintf(filename,"%s-Fulldump_%d.dat",filepart,t);
			printf("output file is %s\n",filename);
			structbox.fpLAMMPSdump=fopen(filename,"w");
			writeFulldump(&p,&structbox,&app,t);
			fclose(structbox.fpLAMMPSdump);

			sprintf(filename,"%s-Anadump_%d.dat",filepart,t);
			printf("output file is %s\n",filename);
			structbox.fpLAMMPSdump=fopen(filename,"w");
			writeAnadump(&p,&structbox,&app,t);
			fclose(structbox.fpLAMMPSdump);
			
			
			sprintf(filename,"%s-surfPoints_%d.dat",filepart,t);
			structbox.fpSurfPoints=fopen(filename,"w");
			writeSurfPoints(&p,&structbox,t);
			fclose(structbox.fpSurfPoints);

			// print analysis files (HiC -- IPD)
			getProxyHiC(&p,&structbox);
			sprintf(filename,"%s-HiCMat.dat",filepart);
			structbox.fpHiC=fopen(filename,"w");
			writeCurrHiC(&p,&structbox);
			fclose(structbox.fpHiC);


			getIPD(&p,&structbox);
			writeConstraints(&p,&structbox,t);
		}
		if (t%(10*p.dump)==0)
		{
			// NOTE: Write restart config, restart surf, save rng state

			sprintf(filename,"%s-Restart.dat",filepart);
			fpRestart=fopen(filename,"w");
			printf("RESTART initialisation\n");
			writeSimRestart(fpRestart,&p,&structbox,t);
			printf("RESTART read config\n");
			fclose(fpRestart);

			sprintf(filename,"%s-surfPoints_%d.dat",filepart,t);
			structbox.fpSurfPoints=fopen(filename,"w");
			writeSurfPoints(&p,&structbox,t);
			writeSurfNeighbourRestartState(&p,&structbox);
			fclose(structbox.fpSurfPoints);

			// print analysis files (HiC -- IPD)
			getProxyHiC(&p,&structbox);
			sprintf(filename,"%s-HiCMat.dat",filepart);
			structbox.fpHiC=fopen(filename,"w");
			writeCurrHiC(&p,&structbox);
			fclose(structbox.fpHiC);

			sprintf(filename,"%s-RNGstart.dat",filepart);
			structbox.fpRNG=fopen(filename,"wb");
			gsl_rng_fwrite(structbox.fpRNG,p.gsl_r);
			fclose(structbox.fpRNG);
		}
		
        integrateLangevinEM(&structbox,&p);
		integrateLangevinEMSurf(&structbox,&p);
		updateGeom(&p,&structbox,structbox.currsig0x,structbox.currsig0z);

        structbox.potEne=energyForce(&structbox,&p);
		 // calc kin energy
        kinEnergy(&structbox,&p);
        structbox.totEne=structbox.potEne+structbox.KE;

		// active stress fluctuation direction
		rgtheta = gauss_var_AT(0,1,&p);
		structbox.sigtheta = structbox.sigtheta + sqrt(2*p.dt/p.tau_theta)*rgtheta;




		// update stressFlucFreq
		rgx = gauss_var_AT(0,1,&p);
		rgz = gauss_var_AT(0,1,&p);

		structbox.currsig0x = structbox.currsig0x + p.surfrestore*p.dt*(p.sig0x - structbox.currsig0x) + sqrt(2.0*p.dt*p.sig0x*p.sigactdel)*cos(structbox.sigtheta) + sqrt(2.0*p.dt*p.sig0x*p.sigdel)*rgx;

		structbox.currsig0z = structbox.currsig0z + p.surfrestore*p.dt*(p.sig0z - structbox.currsig0z) + sqrt(2.0*p.dt*p.sig0z*p.sigactdel)*sin(structbox.sigtheta) + sqrt(2.0*p.dt*p.sig0z*p.sigdel)*rgz ;


		// During anneal window, update control parameters and geometry targets.
        if(t>=p.eqRun && t < 0.5*p.totRun && t%p.dewin==0)
		{
			annealcount+=1;
			p.tem = p.temi + p.dtem*annealcount;
			p.surfSpringCross = p.surfSpringCrossi + p.dssc*annealcount;
			p.sigdel = p.sigdeli + p.dsigdel*annealcount;
			p.lamin_scale = p.lamin_scalei + p.dls*annealcount;

			p.sigactdel = advance_to_final(p.sigactdel,p.dsigactdel,p.sigactdelf,"sigactdel");
			p.actscale = advance_to_final(p.actscale,p.dactscale,p.actscalef,"actscale");
			apply_activity_scale(&p,&structbox);


			p.sig0x = (p.ellai + p.dea*annealcount)*(p.surfSpringSelf/p.surfEta)/(p.surftauinv/p.surfEta);
			p.sig0z = (p.ellci + p.dec*annealcount)*(p.surfSpringSelf/p.surfEta)/(p.surftauinv/p.surfEta);

			if(p.ellai != p.ellaf && p.ellci != p.ellcf)
			{
				p.deb = (p.ellbf - p.ellb)*p.dewin/(1.0*(0.5*p.totRun - t));
				printf("current eb %f -- will change to %f -- %f %f\n",p.ellb,p.ellbi + p.deb*annealcount,p.deb,0.5*p.totRun-t);
				p.ellb = p.ellbi + p.deb;
				updateGeom(&p,&structbox,structbox.currsig0x,structbox.currsig0z);

				printf("annealing geometry e %f sig %f -- e %f sig %f -- e %f sig %f -- tem %f actsc %f sgacdel %f -- lmn %f\n",p.ella,p.sig0x,p.ellb,p.sig0y,p.ellc,p.sig0z,p.tem,p.actscale,p.sigactdel,p.lamin_scale);
			}
		}
        
    }   
	fclose(fpThermo);
	fclose(structbox.fpIPD);
	gsl_rng_free(p.gsl_r);
	
}
