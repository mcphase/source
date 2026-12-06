/**************************************************************************
 *
 * mcphas - program to calculate static magnetic properties (phase diagram)
 *
 * reference: M. Rotter JMMM 272-276 (2004) 481
 **************************************************************************/

#include<mcphas.h>


//int verbose=0;
// for statistics 
int isfull=0;

const char * filemode="w";

#include "myev.h"
#include "mcphas_htcalc.c"
#include "mcphas_fecalc.c"
#include "mcphas_physpropcalc.c"

 
 
// main program
int main (int argc, char **argv)
{ int j,l,doeps=0,linepscf=0,linepsjj=0,tracetest=0;bool inc_cd=false,do_chi2=false;
  double cel=0.0,cv=0,Hchi=0;
  int options=0; // this integer indicates how many command strings belong to 
                 //options 

  int im,verbose=0;
  double stamax=1e33;
  double sta=0;
  int nofreppoints=0,nofconvrep=0;

fprintf(stderr,"**************************************************************************\n");
//fprintf(stderr,"*%i %i %i\n",EDEADLK,EINVAL,ESRCH);
fprintf(stderr,"*  %s \n",MCPHASVERSION);
fprintf(stderr,"* program to calculate static magnetic properties (phase diagram)\n");
fprintf(stderr,"* reference: M. Rotter JMMM 272-276 (2004) 481\n");
fprintf(stderr,"**************************************************************************\n\n");
  
// check command line
int errexit=0;char prefix [MAXNOFCHARINLINE];prefix[0]='\0';
              char readprefix [MAXNOFCHARINLINE];readprefix[0]='\0';
  for (im=1;im<argc;++im)  // im=0  argv[0] is command "mcphasit"
  {if (strcmp(argv[im],"-v")==0) {verbose=1;if (options<im)options=im;}// set verbose mode on
   if (strcmp(argv[im],"-h")==0) errexit=1; // display help message
   if (strcmp(argv[im],"-cd")==0) {inc_cd=true;if (options<im)options=im;} // do classical dipole interaction 
   if (strcmp(argv[im],"-chi2")==0) {do_chi2=true;if (options<im)options=im;} // output devitaion squared and error squared after sta= 
   if (strcmp(argv[im],"-doeps")==0) {doeps=1;if (options<im)options=im;} // do strain epsilon calculation
   if (strcmp(argv[im],"-linepscf")==0) {linepscf=1;if (options<im)options=im;} // do cf strain epsilon calculation linear 
   if (strcmp(argv[im],"-linepsjj")==0) {linepsjj=1;if (options<im)options=im;} // do exchange strain epsilon calculation linear
   if (strcmp(argv[im],"-cel")==0&&im+1<=argc-1)
                                 {cel=strtod (argv[im+1], NULL);  // read stress to apply
                                  if (options<im+1)options=im+1;}
   if (strcmp(argv[im],"-chi")==0&&im+1<=argc-1)
                                 {Hchi=strtod (argv[im+1], NULL);  // read field to apply
                                  if (options<im+1)options=im+1;}
   if (strcmp(argv[im],"-cv")==0&&im+1<=argc-1)
                                  {cv=strtod (argv[im+1], NULL);  // read stress to apply
                                  if (options<im+1)options=im+1;}
   if (strcmp(argv[im],"-a")==0) {filemode="a";if (options<im)options=im;} // append output files
   if (strcmp(argv[im],"-stamax")==0&&im+1<=argc-1)
                                 {stamax=strtod (argv[im+1], NULL); // read stamax
                                  if (options<im+1)options=im+1;}
   if (strcmp(argv[im],"-t")==0&&im+1<=argc-1)
                                 {tracetest=atoi (argv[im+1]); // read tracetest structure index
                                  if (options<im+1)options=im+1;}
   if (strcmp(argv[im],"-prefix")==0&&im+1<=argc-1)
                                 {strcpy(prefix,argv[im+1]); // read prefix
                                  fprintf(stdout,"#prefix for input/ouput filenames: %s\n",prefix);
 				 if (options<im+1)options=im+1;}
  if (strcmp(argv[im],"-read")==0&&im+1<=argc-1)
                                 {strcpy(readprefix,argv[im+1]); // read prefix
                                  fprintf(stdout,"#reading stable points from mcphas ouput files: results/%s*\n",readprefix);
 				 if (options<im+1)options=im+1;}
  }	
  if(cel!=0.0&&doeps==0){fprintf(stderr,"Error mcphas - option -cel requires option -doeps\n");exit(EXIT_FAILURE);}
    inipars inip("mcphas.ini",prefix,"mcphasit");   

    if(errexit==1)(*inip.inis[0]).errexit();
// loop for different prefixes ...
   for(int ninis=0;ninis<inip.nofinis;++ninis)
{
  FILE * fin=NULL; 
  char outfilename[MAXNOFCHARINLINE];
    float x,y,dumm;
  double z,u;
  double T;
  float nn[100];nn[0]=99;
  Vector xv(1,3);
  Vector yv(1,3);
  Vector h(1,HEXT_DIMENSION);

                   

   inipar ini((*inip.inis[ninis]));

 // remove mcphas.log  file unless we are in -a mode
 if(filemode[0]!='a'){ strcpy(outfilename,"./results/");strcpy(outfilename+10,ini.prefix);
                   strcpy(outfilename+10+strlen(ini.prefix),"mcphas.log");
  unlink(outfilename);}

  if(inip.nofinis>1)printf("# Running McPhase with prefix %s\n",ini.prefix);
   ini.doeps=doeps;ini.linepscf=linepscf;ini.linepsjj=linepsjj;ini.include_cd=inc_cd;ini.do_chi2=do_chi2;
   ini.cel=cel; ini.cv=cv; ini.Hchi=Hchi;
   ini.verbose=verbose;

  if (ini.exit_mcphas!=0)
  {ini.exit_mcphas=0;inip.saveexitzero();} // if exit was 1 - save parameters and set exit=0
 if(strcmp(ini.prefix,readprefix)==0&&prefix[0]!='\0')filemode="a";


// as class par load  parameters from file
 strcpy(prefix,ini.prefix);strcpy(prefix+strlen(ini.prefix),"mcphas.j");
fin=fopen(prefix,"rb");if(fin==NULL)strcpy(prefix,"mcphas.j"); else fclose(fin);
 if(ini.verbose==1){printf("reading parameters from file %s and saving ./results/_\n",prefix);}
 par inputpars(prefix,ini.verbose); 


// here save single ion property files to results
  strcpy(prefix,"./results/_");strcpy(prefix+11,ini.prefix);
if(ini.verbose==1){inputpars.save_sipfs(prefix);}else{inputpars.remove_sipfs(prefix);}
// here save input two ion interaction parameters to results/_mcphas.j
  strcpy(prefix+11+strlen(ini.prefix),"mcphas.j");
if(ini.verbose==1){inputpars.save(prefix,0);}else{unlink(prefix);}
           
//if (inputpars.cs.alpha()!=90||inputpars.cs.beta()!=90||inputpars.cs.gamma()!=90)
//   {ini.defaultcolcode(5,4);ini.defaultcolcode(6,5);ini.defaultcolcode(7,6);} 
//     // reset default colcode in ini for low symmetry by default case Hi Hj Hk should be stored
//     // and not Ha Hb Hc ??? removed 26.11.25
      strcpy(prefix,"./results/_");strcpy(prefix+11,ini.prefix);strcpy(prefix+11+strlen(ini.prefix),"mcphas.ini");  
  if(ini.verbose==1){ini.print(prefix);  // copy mcphas.ini to results directory with filename prefixmcphas.ini
            } else {unlink(prefix);}

if(doeps) {
if(ini.nofrndtries<0){fprintf(stderr,"# Error - nofrndtries<0 - Monte Carlo calculations not (yet) possible with strain epsilon.\n");exit(1); }
if(ini.verbose==1&&linepscf){printf("option -linepscf: strain epsilon not used in diagonalisation of single ion Hamiltonian\n");}

// as class par load  parameters derivatives from file
 if(parload(ini.ipx,ini.prefix,"mcphas.djdx",ini.verbose,inputpars))
 { if(!parload(ini.ipy,ini.prefix,"mcphas.djdy",ini.verbose,inputpars,ini.ipx))
       {fprintf(stderr,"# Error - could not open mcphas.djdy \n");exit(1); }
   if(!parload(ini.ipz,ini.prefix,"mcphas.djdz",ini.verbose,inputpars,ini.ipx))
        {fprintf(stderr,"# Error - could not open mcphas.djdz \n");exit(1); }
 fprintf(stderr,"# ... these are no problems, continuing\n");
 }
                 
 // if mcphas.djdeps1-6 exist - read also those
 if(parload(ini.ipeps1,ini.prefix,"mcphas.djdeps1",ini.verbose,inputpars))
 {parload(ini.ipeps2,ini.prefix,"mcphas.djdeps2",ini.verbose,inputpars,ini.ipeps1);
  parload(ini.ipeps3,ini.prefix,"mcphas.djdeps3",ini.verbose,inputpars,ini.ipeps1);
  parload(ini.ipeps4,ini.prefix,"mcphas.djdeps4",ini.verbose,inputpars,ini.ipeps1);
  parload(ini.ipeps5,ini.prefix,"mcphas.djdeps5",ini.verbose,inputpars,ini.ipeps1);
  parload(ini.ipeps6,ini.prefix,"mcphas.djdeps6",ini.verbose,inputpars,ini.ipeps1);
 fprintf(stderr,"# ... these are no problems, continuing\n");
 }

 if(ini.ipx!=NULL&&ini.ipeps1!=NULL)
 {
 if(((*ini.ipx)!=(*ini.ipeps1))>1){fprintf(stderr,"# Error - mcphas.djdx and mcphas.djdeps1 do not match in nofneighbours or neighbour positions\n");exit(1);}
  }
 
 if(ini.verbose==1&&linepsjj){printf("option -linepsj: neglecting strain dependence of two ion interactions when calculating mean fields in mean field loop\n");}
          } // doeps
 
 if(ini.verbose==1&&inc_cd){printf("option -cd: including classical dipole interaction in approximation by Bowden when calculating mean fields in mean field loop\n");}
  if(ini.verbose==1&&do_chi2){printf("option -chi2: outputting deviation squared and error squared for each data point to fit\n");}
if(ini.verbose==1&&cel!=0.0){printf("option -cel %g: calculating elastic constants by applying additional stress of %g\n",ini.cel,ini.cel);}
if(ini.verbose==1&&Hchi!=0.0){printf("option -chi %g: calculating magnetic susceptiblity by applying additional magnetic field of %g\n",ini.Hchi,ini.Hchi);}
 if(ini.verbose==1&&cv!=0.0){printf("option -cv %g: calculating specific heat by applying small temperature step %g\n",ini.cv,ini.cv);}
          
  Vector Imax(1,inputpars.cs.nofatoms*inputpars.cs.nofcomponents);
  Vector Imom(1,inputpars.cs.nofcomponents);
  Vector mmax(1,3*inputpars.cs.nofatoms);
  Vector mmom(1,3);
  Vector h1(1,inputpars.cs.nofcomponents),h1ext(1,HEXT_DIMENSION);h1ext=0;
 if(doeps){printf("#Inverting Elastic Constants Matrix\n");
  inputpars.Cel.Inverse();
          }
//determine saturation momentum (used for scaling the plots, generation of qvectors)
if(ini.verbose==1){printf("determine saturation momentum running singleion calculations for different fields\n");}
T=1.0;for(l=1;l<=inputpars.cs.nofatoms;++l){h1=0;(*inputpars.jjj[l]).Icalc_parameter_storage_init(h1,h1ext,T); // initialize eigenstate matrix
      for (im=1;im<=inputpars.cs.nofcomponents;++im){h1ext=0;h1=0;h1(im)=20*MU_B; //just put some high field
                            (*inputpars.jjj[l]).Icalc(Imom,T,h1,h1ext,z,u,(*inputpars.jjj[l]).Icalc_parstorage);
                            Imax(inputpars.cs.nofcomponents*(l-1)+im)=Imom(im);
                           //if(ini.verbose==1)printf("Imax(%i)=%g\n",inputpars.cs.nofcomponents*(l-1)+im,Imax(inputpars.cs.nofcomponents*(l-1)+im));
			   }
      for (im=1;im<=3;++im){h1=0;h1ext=0;h1ext(im)=20; //just put some high field
                          (*inputpars.jjj[l]).mcalc(mmom,T,h1,h1ext,(*inputpars.jjj[l]).Icalc_parstorage);
                            mmax(3*(l-1)+im)=mmom(im);
                           //if(ini.verbose==1)printf("mmax(%i)=%g ",3*(l-1)+im,mmax(3*(l-1)+im));
			   }      }
if(ini.verbose==1)printf("... done\n");
                            

T=0.0;h=0;
// load testspinconfigurations (nooftstspinconfigurations,init-file,sav-file)
    strcpy(prefix,ini.prefix);strcpy(prefix+strlen(ini.prefix),"mcphas.tst");
    fin=fopen(prefix,"rb");if(fin==NULL)strcpy(prefix,"mcphas.tst");else    fclose(fin);
    if(tracetest!=0){fprintf(stderr,"# ATTENTION: option -t %i - tracing only test structure number %i from file %s\n",tracetest,tracetest,prefix); }           
    strcpy(outfilename,"./results/");strcpy(outfilename+10,ini.prefix);strcpy(outfilename+10+strlen(ini.prefix),"mcphas.tst");
    testspincf testspins (ini.maxnoftestspincf,prefix,outfilename,inputpars.cs.nofatoms,inputpars.cs.nofcomponents);
    ini.testspins=&testspins;

    strcpy(prefix,"./results/_");strcpy(prefix+11,ini.prefix);
    strcpy(prefix+11+strlen(ini.prefix),"mcphas.tst");
   if(ini.verbose==1){testspins.save(prefix,"w");
                  }else{unlink(prefix);}
    strcpy(outfilename,"./results/");strcpy(outfilename+10,ini.prefix);strcpy(outfilename+10+strlen(ini.prefix),"mcphas.qvc");
    qvectors testqs (ini.qmin,ini.qmax,ini.deltaq,ini.maxqperiod,ini.maxnofspins,inputpars,Imax,outfilename,ini.verbose);
    ini.testqs=&testqs;
// declare variable physprop (typa class physproperties)

   physproperties physprop(ini.nofspincorrs,ini.maxnofhkls,inputpars.cs);
// *** calculate electrical polarisation (static, from ionic charges and positions, electret matter)               
  if(fabs(inputpars.totalcharge)<SMALLCHARGE)
{Vector rijk(1,3);
for (l=1;l<=inputpars.cs.nofatoms;++l){
// Problem : surface effect !! how to calculate polarisation !????
// try - use wigner seitz cell 
    Vector dr1r2r3(1,3),xyz(1,3);
    dr1r2r3=inputpars.rez*(*inputpars.jjj[l]).xyz; // transform dadbdc to primitive lattice
    for(int n=1;n<=3;++n){
    while(dr1r2r3(n)>0.5)dr1r2r3(n)-=1.0; // shift position into the wigner seitz cell
    while(dr1r2r3(n)<-0.5)dr1r2r3(n)+=1.0;
    if(fabs(dr1r2r3(n)-0.5)<SMALLPOSITIONDEVIATION)dr1r2r3(n)=0.0; // if it is exactly at the edge - split atom and put half at +0.5 and -0.5 and sum --> results
    if(fabs(dr1r2r3(n)+0.5)<SMALLPOSITIONDEVIATION)dr1r2r3(n)=0.0; // --> in the same contribution as putting atom at 0. thus put it at origin for this purpose
    } 
    xyz=inputpars.cs.r*dr1r2r3; // transform back to dadbdc 
     dadbdc2ijk(rijk,xyz, inputpars.cs.abc); 
                      // transforms vector xyz given in terms of abc
                      // to ijk coordinate system (in summing dipole moments it is not necessary to consider
                     //  the subcell vector of the magnetic unit cell - this will cancel in summation anyway)
     physprop.Pel0+=rijk*(*inputpars.jjj[l]).charge; // sum dipolar moments
}physprop.Pel0/=inputpars.cs.pVol(); // divide by number of primitive cells in supercelland Vol of prim unitcell
// thus we have not Pel in units of |e|A/A^3=|e|/A^2. For SI we need it in C/m^2
// |e|=1.602189e-19 Coulomb
// A=1e-10 m
// i.e. |e|/A^2=1.602189e+1=16.02189 C/m^2
 physprop.Pel0*=16.02189;
  if(ini.verbose==1){printf(".. calculating electrical Polarisation\n");}
}else
{physprop.Pel0=0;
 if(ini.verbose==1)printf("...unit cell total charge=%g calculating electrical Polarisation does not make sense\n",inputpars.totalcharge);                              
}
// ***********************************************
#ifdef _THREADS
if(NUM_THREADS>256){fprintf(stderr,"Error mcphas: too many threads required - change hardcode limit 256 in mcphas_htcalc.c line 69 and recompile\n");exit(EXIT_FAILURE);}
                  for (int ithread=0; ithread<NUM_THREADS; ithread++) 
                    tin[ithread] = new htcalc_input(0,ithread,&inputpars);
#endif
int nof_args=argc-1-options;
fin=NULL; 
switch(nof_args){
case 0: break;
case 1: {ini.xv=0;ini.yv=0; // set xv xy zero to tell ini, that we are in read file mode
         fin=fopen_errchk (argv[argc-1],"rb");
                              printf("reading HT points from %s\n",argv[argc-1]);
         break; }   //input from file
case 2: ini.xmin=strtod (argv[options+1], NULL);ini.xmax=ini.xmin; // x y is given
        ini.ymin=strtod (argv[options+2], NULL);ini.ymax=ini.ymin; // x y is given
        break;
case 4:ini.xmax=ini.xmin; // T Hi Hj Hk given
       break;
case 7:{ ini.xmax=ini.xmin;// out1. out7 given
       for(int i=1;i<=NOF_USRDEFCOLS;++i){
       nn[i]=strtod (argv[options+i], NULL);}
       break; }
default: fprintf(stderr,"error: mcphasit - wrong number of parameters after options (%i) - exiting\n",nof_args);
        return 1;
}

print_time_estimate_until_end(-1.0); // reset timer

// loop different H /T points in phase diagram
for (x=ini.xmin;x<=ini.xmax;x+=ini.xstep)
 { //begin initialize display file
   strcpy(prefix,"./results/.");strcpy(prefix+11,ini.prefix);
   strcpy(prefix+11+strlen(ini.prefix),"mcphas.fum");
   FILE * fout;fout = fopen_errchk (prefix,"w");
   fprintf (fout, " %4.4g %6.6g  %4.4g %4.4g %4.4g %4.4g %4.4g %8.8g %8.8g  %4.4g %4.4g %4.4g %4.4g\n",
            0.0,ini.ymin,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,-Max(mmax),0.0,0.0);
   fprintf (fout, " %4.4g %6.6g  %4.4g %4.4g %4.4g %4.4g %4.4g %8.8g %8.8g  %4.4g %4.4g %4.4g %4.4g\n",
            0.0,ini.ymax+1e-4,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,Max(mmax),0.0,0.0);
   fclose(fout); //end initialize display file
  
  for (y=ini.ymin;y<=ini.ymax;y+=ini.ystep)
  {//correct some of input errors in parameters ini (if there are any)
   if (ini.xstep<0){ini.xstep=-ini.xstep;}
   if (ini.ystep<0){ini.ystep=-ini.ystep;}
   if (ini.xmin>ini.xmax){dumm=ini.xmin;ini.xmin=ini.xmax;ini.xmax=dumm;}
   if (ini.ymin>ini.ymax){dumm=ini.ymin;ini.ymin=ini.ymax;ini.ymax=dumm;}
   
switch(nof_args){
   case 1:  //should T-H values be read from file ?
   {while (feof(fin)==0&&(0==inputline(fin,nn)||ini.calcTHfromnn(x,y,T,h,nn,inputpars.cs)==false)){;}  // if yes -> input them
    if (feof(fin)!=0) goto endproper;
    //x=nn[1];y=nn[2];T=nn[3];h=0;h(1)=nn[5];h(2)=nn[6];h(3)=nn[7];
    // column 5 6 7 are the direction of h given by its components in i j k coordinates
    // --> replaced  above by      -------------^
   // ini.calcTHfromnn(T,h,nn,inputpars.cs): set external field and Temperature given nn as input from file with meaning defined by out1-7 in mcphas.ini
   // returns true if successful  (NormH NormE x y are not used)


   // do some time estimate until end
   long current = ftell(fin);

   if (current != -1L && fseek(fin, 0, SEEK_END) == 0) {
    long end = ftell(fin);

    if (end > 0 && fseek(fin, current, SEEK_SET) == 0) {
        double frac = (double)(end-current) / (double)(current+1);
        print_time_estimate_until_end(frac);
                                                       }
    }

   
    break;
   }
   case 2: ini.calcTHfromxy(T,h,x,y,inputpars.cs);
    break;
   case 4: T=strtod (argv[options+1], NULL);
           h(1)=strtod (argv[options+2], NULL);
           h(2)=strtod (argv[options+3], NULL);
           h(3)=strtod (argv[options+4], NULL);
    break;
   case 7: ini.calcTHfromnn(x,y,T,h,nn,inputpars.cs);
    break;
 default:
   {
   //if parameters outside specified region then put them into it ...
    if (x<ini.xmin) x=ini.xmin;
    if (y<ini.ymin) y=ini.ymin;    
    ini.calcTHfromxy(T,h,x,y,inputpars.cs);
    ini.time_estimate_until_end(x,y);
  break;} 
  }        

if(ini.verbose==1){printf("Ha Hb Hc are components of magnetic field with respect to the Bravais lattice unit vectors ^a=a/|a|  ^b=b/|b| ^c=c/|c|\n");
 if (inputpars.cs.alpha()!=90||inputpars.cs.beta()!=90||inputpars.cs.gamma()!=90)
              {printf("Hi Hj Hk refer to components of magnetic field with respect to Euclidean Coordinates ijk defined by  j||b, k||(a x b) and i normal to k and j\n");}
}
      physprop.x=x;physprop.y=y;
      physprop.T=T;
      physprop.Hint=h; // initialise Hint with H in order to work the
   // check if calculation results should and can be read (returns j=0)
int parsread=1;
j=1;if(readprefix[0]!='\0'){j=physprop.read(inputpars,readprefix,ini);parsread=j;}
                 // on successful read return j=0, otherwise
                 // return j=1
// if read is not successful (j=1) then calculate physical properties at HT- point
if (j==1){physprop.noffecalccalls=0;
          physprop.nofmaxloopDiv=0;
          physprop.nofmaxspinschangeDiv=0;
          float rr=fmodf(ini.repeat-0.00001,1.0);
          double maxstamf=ini.maxstamf;int rep;
          int maxnofmfloops=ini.maxnofmfloops;
          double maxspinchange=ini.maxspinchange;
          for(rep=0;rep<=floor(ini.repeat)&&j>0;++rep)
          {j=htcalc(x,y,h,T,ini,inputpars,testqs,testspins,physprop,tracetest);
          // returns j=0 if successfull
 //  --> if no spinconfiguration has been found at ht point
 // returns j=1 if recalculation of fe yields too different value
 // returns j=2 if prevailing problem is maxnofmfloops reached
 // returns j=3 if prevailing problem is maxspinchange is reached  
          if(rep+1<=floor(ini.repeat)){
           switch (j)
           {case 1: ini.maxstamf*=rr;printf("repeating with maxstamf=%g\n",ini.maxstamf);
                    break;
            case 2: ini.maxnofmfloops/=rr;printf("repeating with maxnofmfloops=%i\n",ini.maxnofmfloops);
                    break;
            case 3: ini.maxspinchange/=rr;printf("repeating with maxspinchange=%g \n",ini.maxspinchange);
                    break;
            default:  ;
           }
                                       }
          } if(rep>1){++nofreppoints;ini.nofreppoints=nofreppoints;
                      if(j==0){++nofconvrep;ini.nofconvrep=nofconvrep;}
                     }

        // if cv!=0 attempt to calculate specific heat by applying a temperature step
       if(cv!=0)
         {physproperties pp(physprop);
          double T1=T+cv;if(htcalc(x,y,h,T1,ini,inputpars,testqs,testspins,pp,tracetest)!=0)
                  physprop.cv=0;
                else
                  physprop.cv=(pp.u-physprop.u)/cv; // calculate specific heat 
         }
       // if cel!=0 attempt to calculate elastic constants by applying stress
       if(cel!=0)
         {physproperties pp(physprop);
          Matrix s(1,6,1,6);//myPrintVector(pp.sps.epsilon,"Initial Strain");
          int cel_not_stable=0;
          for(int n=1;n<=6;++n){h(6+n)+=cel;if(ini.verbose){printf("Applying");Vector stress(h(7,12));myPrintVector(stress,"Stress s1-6");}
                                cel_not_stable+=htcalc(x,y,h,T,ini,inputpars,testqs,testspins,pp,tracetest);
                                h(6+n)-=cel;if(ini.verbose){myPrintVector(pp.sps.epsilon,"Calculated Strain eps1-6");}
                                for(int m=1;m<=6;++m)s(n,m)=(pp.sps.epsilon(m)-physprop.sps.epsilon(m))/cel;
                               }  // sigma=cel* eps    eps=s*sigma
          // s and cel must be symmetric, thus if s is not - symmetrize it by averaging off diagonal elements
          s=0.5*(s+s.Transpose());
          if(cel_not_stable!=0)physprop.cel=0;
          else                 physprop.cel=s.Inverse();     
          //myPrintMatrix(s,"Matrix s:");
         }
        if(Hchi!=0)
         {physproperties pp(physprop);
          Matrix chi(1,3,1,3);//myPrintVector(pp.sps.epsilon,"Initial Strain");
          int Hchi_not_stable=0;
          for(int n=1;n<=3;++n){h(n)+=Hchi;if(ini.verbose){printf("Applying");Vector field(h(1,3));myPrintVector(field,"Stress Hi Hj Hk (T)");}
                                Hchi_not_stable+=htcalc(x,y,h,T,ini,inputpars,testqs,testspins,pp,tracetest);
                                h(n)-=Hchi;if(ini.verbose){myPrintVector(pp.m,"Calculated Moment");}
                                for(int m=1;m<=3;++m)chi(n,m)=(pp.m(m)-physprop.m(m))/Hchi;
                               }  
         if(Hchi_not_stable!=0)physprop.chi=0;
          else                 physprop.chi=chi;     
          //myPrintMatrix(s,"Matrix s:");
         }
         ini.maxspinchange=maxspinchange;
         ini.maxnofmfloops=maxnofmfloops;
         ini.maxstamf=maxstamf;
         physprop.nofrepeats=rep;
         }
       Vector M(1,3);Vector P(1,3);M=0;P=0;

       switch (j)
       {case 0:
            //good results -> save physical properties of HT-point
	    //sta=(sta*ini.nofstapoints+physprop.save (filemode,j,inputpars))/(ini.nofstapoints+1);
          // 12.3.07 fancy calculation above substituted by normal summing of sta
          if(strcmp(ini.prefix,readprefix)!=0||prefix[0]=='\0'||parsread!=0) 
            // save physprops and increase sta here if   (i) prefix is not equal readprefix 
            //                                       or  (ii) no prefix is used 
            //                                       or (iii) HT point has not been read from old calculation
           {sta+=physprop.save (filemode,j,ini,inputpars,ini.prefix);ini.sta=sta;}
          else
           {  // do not save physprops and do not increase sta if prefix=readprefix and HT point has been read from old calculation
               M=physprop.mu0M();// magnetisation mu0*M(Tesla) 
               P=physprop.Pdiveps0(); //  Polarisation/epsilon0 (V/m)

            ini.print_usrdefcols(stdout,x,y,T,physprop.Hint,inputpars.cs.abc,M,P,true);printf("\n");}
   	    ++ini.nofstapoints;
          if (sta>stamax){fprintf(stdout,"#! stamax=%g exceeded - exiting\n",stamax);goto endproper;}
            //else{fprintf(stdout,"#! stamax=%g sta=%g\n",stamax,sta);}
	      break; 
         case 1:
         case 2:
         case 3: //ht calculation leads to no results- save dummy line
                fprintf(stderr,"Warning mcphas: no stable structure found at ");
                ini.print_usrdefcols(stderr,x,y,T,physprop.Hint,inputpars.cs.abc,M,P,true);fprintf(stderr,"\n");
// T= %g K / Ha= %g Hb= %g Hc= %g  T\n",
//                 physprop.T,physprop.Hint(1),physprop.Hint(2),physprop.Hint(3));
 	         physprop.save (filemode,j,ini,inputpars,ini.prefix);
		 //sta+=1.0; // increment sta because within manifold of spincf no good solution could be found
     	      ++ini.noffailedpoints;
	      break;	 
	 default:  ;
	}

 if(fin!=NULL){y=ini.ymin-ini.ystep;} // this is to switch off xy loop if xy points are read from 
                       // file or 
if(nof_args>1){break;} // ext parameters given in command line --> only one point, break

    } // end of loop y
if(nof_args>1){break;} // ext parameters given in command line --> only one point, break
 }  // end of loop x
endproper:
  testspins.save(filemode);testqs.save(filemode);
   if(nof_args==1) fclose(fin);
   ini.finish_mcphas();
#ifdef _THREADS
for (int ithread=0; ithread<ini.nofthreads; ithread++) delete tin[ithread];
#endif

 }
   fprintf(stderr,"**********************************************\n");
   fprintf(stderr,"          End of Program mcphas\n");
   fprintf(stderr," reference: M. Rotter JMMM 272-276 (2004) 481\n");
   fprintf(stderr,"**********************************************\n");
if(sta>stamax){exit(EXIT_FAILURE);}
return(0);
}

