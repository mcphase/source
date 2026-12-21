/**************************************************************************
 *
 * anisotropy - program to calculate magnetic anisotropy
 *
 **************************************************************************/

#include<mcphas.h>

const char * filemode="w";
// for statistics 
int isfull=0;
//int verbose=0;
#include "myev.h"
#include "mcphas_htcalc.c"
#include "mcphas_fecalc.c"
#include "mcphas_physpropcalc.c"

int rephtcalc(Vector & Happ,double T,inipar & ini,par & inputpars,qvectors & testqs,
             testspincf & testspins, physproperties & physprops)
{int j=1;

float rr=fmodf(ini.repeat-0.00001,1.0);
          double maxstamf=ini.maxstamf;int rep;float  x=0,y=0;
          int maxnofmfloops=ini.maxnofmfloops,maxspinchange=ini.maxspinchange;
          for(rep=0;rep<=floor(ini.repeat)&&j>0;++rep)
          {j=htcalc(x,y,Happ,T,ini,inputpars,testqs,testspins,physprops,0);
          // returns j=0 if successfull
 //  --> if no spinconfiguration has been found at ht point
 // returns j=1 if recalculation of fe yields too different value
 // returns j=2 if prevailing problem is maxnofloops reached
 // returns j=3 if prevailing problem is maxspinchange is reached  
           switch (j)
           {case 1: ini.maxstamf*=rr;printf("#repeating with maxstamf=%g\n",ini.maxstamf);
                    break;
            case 2: ini.maxnofmfloops/=rr;printf("#repeating with maxnofmfloops=%i\n",ini.maxnofmfloops);
                    break;
            case 3: ini.maxspinchange/=rr;printf("#repeating with maxspinchange=%g\n",ini.maxspinchange);
                    break;
            default:  ;
           }
          }if(rep>0){++ini.nofreppoints;
                      if(j==0){++ini.nofconvrep;}
                     }
         ini.maxspinchange=maxspinchange;
         ini.maxnofmfloops=maxnofmfloops;
         ini.maxstamf=maxstamf;

return j;
}


// main program
int main (int argc, char **argv)
{  std::clock_t startcputime=std::clock();
  char sipffilename[MAXNOFCHARINLINE];
  int im,l,nofsteps;
  int do_sipffile=0;
  int nofthreads=1;
  int Tsteps=0;
  double z,u;
  double H,Tend,Tstart;
  Vector xv(1,3);
  Vector yv(1,3);
  Vector h(1,3);
  
fprintf(stderr,"#**************************************************************************\n");
fprintf(stderr,"#*\n");
fprintf(stderr,"#* anisotropy - program to calculate magnetic anisotropy \n");
fprintf(stderr,"#*\n");
fprintf(stderr,"#**************************************************************************\n\n");
int poly=0,P,doeps=0;//single crystal
// check command line
// options ?
int linepscf=0,linepsjj=0;int options=0,verbose=0;bool inc_cd=false;
for (int im=1;im<argc;++im) 
  {if (strcmp(argv[im],"-v")==0) {verbose=1;if (options<im)options=im;}// set verbose mode on
   if (strcmp(argv[im],"-h")==0) exit(EXIT_FAILURE); // display help message
   if (strcmp(argv[im],"-a")==0) {filemode="a";if (options<im)options=im;} // append output files
   if (strcmp(argv[im],"-cd")==0) {inc_cd=true;if (options<im)options=im;} // do classical dipole interaction 
   if (strcmp(argv[im],"-doeps")==0) {doeps=1;if (options<im)options=im;} // do strain epsilon calculation
   if (strcmp(argv[im],"-linepscf")==0) {linepscf=1;if (options<im)options=im;} // do cf strain epsilon calculation linear 
   if (strcmp(argv[im],"-linepsjj")==0) {linepsjj=1;if (options<im)options=im;} // do exchange strain epsilon calculation linear
  }
  
//T H xn yn zn nofsteps 
  if(argc<4+options){fprintf(stderr,"ERROR anisotropy: too few parameters\n");exit(EXIT_FAILURE);}
  Tstart=strtod (argv[1+options], NULL); 
  H=strtod (argv[2+options], NULL); 
//printf("#Tstart=%g H=%g\n",Tstart,H);
Vector direction(1,3);
if (strcmp(argv[3+options],"-p")==0){P=4+options;poly=1;//polycrystal
                    
                            }
else{P=6+options;
  direction(1)=strtod (argv[3+options], NULL); 
  direction(2)=strtod (argv[4+options], NULL); 
  direction(3)=strtod (argv[5+options], NULL); 
}  

nofsteps=(int)strtod (argv[P], NULL); 
  double dtheta=PI/abs(nofsteps)+0.000001;

if (argc>P+1){if (strcmp(argv[P+1],"-Tsteps")==0)
              {Tsteps=(int)fabs(strtod(argv[P+2],NULL));
               Tend=strtod(argv[P+3],NULL);P+=3;}
             }
if(poly==0){Tsteps=0;}
if(!Tsteps){Tend=Tstart;} 
++Tsteps;Vector T(1,Tsteps); // Tsteps= number of temperatures to calculate
T(1)=Tstart;for(int Ti=1;Ti<Tsteps;++Ti){T(Ti+1)=T(Ti)+(Tend-Tstart)/(Tsteps-1);} //set T's
//printf("T(1)=%g\n",T(1));
if (argc>P+1){if (strcmp(argv[P+1],"-r")==0)
                 {do_sipffile=1;strcpy(sipffilename,argv[P+2]);
                 }
            }
Vector x(1,3),r1(1,3),r2(1,3);x=0;x(1)=1;

if(poly==0){
 direction/=Norm(direction); // normalize
// now get r1 and r2 which are the basis vectors of the plane of rotation
  if (fabs(direction*x)>0.95){x=0;x(2)=1;}
 r1=x - (direction*x)*direction;
 r1/=Norm(r1);xproduct(r2,direction,r1);
 r2/=Norm(r2);
        }

 FILE * fout;fout=fopen_errchk("./results/anisotropy.out",filemode);
if(poly==0){
fprintf(fout,
"# output file of program: anisotropy @command\n"
"#! displayxtext=azimuth(deg) in plane perpendicular to [%g %g %g] direction\n"
"#! displayytext=M||H(mub/ion)\n"
"#! displaytitle= Anisotropy plot T=%g az=0 corresponds to [%g %g %g]\n"
"#1         2          3    4      5     6     7      8           9	      10          11          12          13\n"
"#phi(deg) theta(deg) T[K] |H|[T] Hx[T] Hy[T] Hz[T] azimuth(deg) |M|[muB/ion] Mx[muB/ion] My[muB/ion] Mz[muB/ion] MparallelH[muB/ion]\n",direction(1),direction(2),direction(3),T(1),r1(1),r1(2),r1(3));
}else{

fprintf(fout,
"# output file of program: anisotropy @command\n"
"#! displayxtext=theta(deg)\n"
"#! displayytext=M||H(mub/ion)\n"
"#! displaytitle= Polycrystal Calculation Results - T=%g dependence on polar angle theta\n"
"#1         2          3    4      5     6     7      8           9	      10          11          12          13\n"
"#phi(deg) theta(deg) T[K] |H|[T] Hx[T] Hy[T] Hz[T] azimuth(deg) |M|[muB/ion] Mx[muB/ion] My[muB/ion] Mz[muB/ion] MparallelH[muB/ion]\n",T(1));
}
// ***********************************************
if(do_sipffile){
 jjjpar jjj(0,0,0,sipffilename,argc-9);
  if(verbose==1){jjj.save_sipf("./results/_");}else{jjj.remove_sipf("./results/_");}
 int nofcomponents=argc-(P+3);
 Vector Hxc(1,nofcomponents);Hxc=0;fprintf(stdout,"# exchange fields:");
 for(int j=1;j<=nofcomponents;++j){Hxc(j)=strtod (argv[j+2+P], NULL); 
 fprintf(stdout," %6.4g",Hxc(j));}fprintf(stdout,"\n");
 h=0;Matrix m(1,3,1,Tsteps);
 jjj.Icalc_parameter_storage_init(Hxc,h,T(1));
if(poly==0){
 // loop different H 
 for(double az=0;az<2*PI-0.00001;az+=2*PI/nofsteps)
 {h=H*(cos(az)*r1+sin(az)*r2);
  double phi=PI/2;if(h(2)<0){phi=3*PI/2;}
  if(h(1)>0.001&&h(2)>=0){phi=atan(h(2)/h(1));}
  if(h(1)>0.001&&h(2)<0){phi=atan(h(2)/h(1))+2*PI;}
  if(h(1)<-0.001){phi=atan(h(2)/h(1))+PI;}
  double theta=acos(h(3)/H);
  print_time_estimate_until_end((2*PI-az)/(az+2*PI/nofsteps),"anisotropyit");//ratio = nofpointstodo / nofpointsdone

  jjj.mcalc(m,T,Hxc,h,jjj.Icalc_parstorage);
            //save physical properties of HT-point
    for(int Ti=1;Ti<=1;++Ti)fprintf(fout,"%6.3f  %6.3f  %6.3f  %6.3f   %6.3f %6.3f %6.3f   %6.3f   %6.3f   %6.3f %6.3f %6.3f %6.3f\n",
           phi*180/PI,theta*180/PI,T(Ti),H,h(1),h(2),h(3),az*180/PI,Norm(m.Column(Ti)),m(1,Ti),m(2,Ti),m(3,Ti),m.Column(Ti)*h/Norm(h));  
 }      
       } // poly==0
else
 {// loop sphere

 int ct=0; Vector mpoly(1,Tsteps);mpoly=0;
 for (double theta=dtheta;theta<PI;theta+=dtheta){ 
 double  dphi=dtheta*PI/4/sin(theta);
  for (double phi=0;phi<2*PI;phi+=dphi){
 h(1)=H*sin(theta)*cos(phi);
 h(2)=H*sin(theta)*sin(phi);
 h(3)=H*cos(theta);
 jjj.mcalc(m,T,Hxc,h,jjj.Icalc_parstorage);
            //save physical properties of HT-point 1
    fprintf(fout,"%6.3f  %6.3f  %6.3f  %6.3f   %6.3f %6.3f %6.3f   %6.3f   %6.3f   %6.3f %6.3f %6.3f %6.3f\n",
           phi*180/PI,theta*180/PI,T(1),H,h(1),h(2),h(3),theta*180/PI,Norm(m.Column(1)),m(1,1),m(2,1),m(3,1),m.Column(1)*h/Norm(h)); 
  ++ct;mpoly+=h*m/Norm(h);
print_time_estimate_until_end(16/(ct*dtheta*dtheta)-1,"anisotropyit");


 }} 
fprintf(stdout,"#\n#1    2        3\n#T(K) H(Tesla) Mpolycrystal(muB) \n");
 mpoly/=ct;for(int Ti=1;Ti<=Tsteps;++Ti){
  fprintf(stdout,"%6.3f %6.3f %6.3f \n",T(Ti),H,mpoly(Ti));
 fprintf(fout,"# T= %6.3f  K Hexternal= %6.3f Tesla Mpolycrystal=%6.3f \n",T(Ti),H,mpoly(Ti));
                                        }
 }      // poly==0
}else{  // !do sipf
// as class par load  parameters from file
 if(verbose==1){printf("reading parameters from file mcphas.j\n");}
 char prefix [MAXNOFCHARINLINE];prefix[0]='\0';
char outfilename [MAXNOFCHARINLINE];
 inipar ini("mcphas.ini",prefix,"anisotropyit");
// remove mcphas.log  file unless we are in -a mode
  if(filemode[0]!='a'){strcpy(outfilename,"./results/");strcpy(outfilename+10,ini.prefix);
                   strcpy(outfilename+10+strlen(ini.prefix),"mcphas.log");
  unlink(outfilename);
                   }
 ini.doeps=doeps;ini.linepscf=linepscf;ini.linepsjj=linepsjj;ini.include_cd=inc_cd;
ini.nofstapoints=0;ini.verbose=verbose;
 if(doeps&&ini.nofrndtries<0){fprintf(stderr,"# Error - nofrndtries<0 - Monte Carlo calculations not (yet) possible with strain epsilon.\n");exit(1); }
 par inputpars("./mcphas.j",ini.verbose ); 
 if(ini.verbose==1) {inputpars.save("./results/_mcphas.j",0);}else{unlink("./results/_mcphas.j");} 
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
 
 nofthreads = ini.nofthreads;
  Vector Imax(1,inputpars.cs.nofatoms*inputpars.cs.nofcomponents);
  Vector Imom(1,inputpars.cs.nofcomponents);
  Vector h1(1,inputpars.cs.nofcomponents),h1ext(1,HEXT_DIMENSION);h1ext=0; 
if(doeps){printf("#Inverting Elastic Constants Matrix\n");
  inputpars.Cel.Inverse();
          }
  // here save single ion property files to results
  if(ini.verbose==1){inputpars.save_sipfs("./results/_");}else{inputpars.remove_sipfs("./results/_");}
  //determine saturation momentum (used for scaling the plots, generation of qvectors)
  for(l=1;l<=inputpars.cs.nofatoms;++l){h1=0;(*inputpars.jjj[l]).Icalc_parameter_storage_init(h1,h1ext,T(1)); // initialize eigenstate matrix

  for (im=1;im<=inputpars.cs.nofcomponents;++im){h1ext=0;h1=0;h1(im)=20*MU_B; //just put some high field
                            (*inputpars.jjj[l]).Icalc(Imom,T(1),h1,h1ext,z,u,(*inputpars.jjj[l]).Icalc_parstorage);
                            Imax(inputpars.cs.nofcomponents*(l-1)+im)=Imom(im);
                                              }
                                  }
#ifdef _THREADS
if(NUM_THREADS>256){fprintf(stderr,"Error mcphas: too many threads required - change hardcode limit 256 in mcphas_htcalc.c line 69 and recompile\n");exit(EXIT_FAILURE);}
                  for (int ithread=0; ithread<NUM_THREADS; ithread++) 
                    tin[ithread] = new htcalc_input(0,ithread,&inputpars);
#endif

 // load testspinconfigurations (nooftstspinconfigurations,init-file,sav-file)
   testspincf testspins (ini.maxnoftestspincf,"./mcphas.tst","./results/mcphas.tst",inputpars.cs.nofatoms,inputpars.cs.nofcomponents);
   ini.testspins=&testspins;
   if(ini.verbose==1){testspins.save("./results/_mcphas.tst",filemode);}else{unlink("./results/_mcphas.tst");}
   qvectors testqs (ini.qmin,ini.qmax,ini.deltaq,ini.maxqperiod,ini.maxnofspins ,inputpars,Imax,"./results/mcphas.qvc",ini.verbose);
   ini.testqs=&testqs;
 // declare variable physprop (typa class physproperties)
   physproperties physprop(ini.nofspincorrs,ini.maxnofhkls,inputpars.cs);
	    int s=0;

if(poly==0){
 // loop different H /T points in phase diagram
 for(double az=0;az<2*PI-0.00001;az+=2*PI/nofsteps)
 {h=H*(cos(az)*r1+sin(az)*r2);
  double phi=PI/2;if(h(2)<0){phi=3*PI/2;}
  if(h(1)>0.001&&h(2)>=0){phi=atan(h(2)/h(1));}
  if(h(1)>0.001&&h(2)<0){phi=atan(h(2)/h(1))+2*PI;}
  if(h(1)<-0.001){phi=atan(h(2)/h(1))+PI;}
  double theta=acos(h(3)/H);
   // set field        
      physprop.T=T(1);
      physprop.Hint(1)=h(1);
      physprop.Hint(2)=h(2);
      physprop.Hint(3)=h(3);
   print_time_estimate_until_end((2*PI-az)/(az+2*PI/nofsteps),"anisotropyit");//ratio = nofpointstodo / nofpointsdone
 //calculate physical properties at HT- point
   s=rephtcalc(physprop.Hint,T(1),ini,inputpars,testqs,testspins,physprop);
   //save physical properties of HT-point
   if(s==0)++ini.nofstapoints;
   else {++ini.noffailedpoints;fprintf(stderr,"# Warning anisotropyit: femin positive ... no stable structure found at  T= %g K / Ha= %g Hb= %g Hc= %g  T\n",
                 physprop.T,h(1),h(2),h(3));}
    fprintf(fout,"%6.3f  %6.3f  %6.3f  %6.3f   %6.3f %6.3f %6.3f   %6.3f   %6.3f   %6.3f %6.3f %6.3f %6.3f\n",
           phi*180/PI,theta*180/PI,T(1),H,h(1),h(2),h(3),az*180/PI,Norm(physprop.m),physprop.m(1),physprop.m(2),physprop.m(3),physprop.m*h/Norm(h));  
  physprop.save(filemode,s,ini,inputpars,"anisotropy_"); 

  } // H/T loop 
 }
else
{int ct=0; Vector mpoly(1,Tsteps);mpoly=0;
 for (double theta=dtheta;theta<PI;theta+=dtheta){ 
 double  dphi=dtheta*PI/4/sin(theta);
  for (double phi=0;phi<2*PI;phi+=dphi){
 h(1)=H*sin(theta)*cos(phi);
 h(2)=H*sin(theta)*sin(phi);
 h(3)=H*cos(theta);
for(int Ti=1;Ti<=Tsteps;++Ti){ // set field        
      physprop.T=T(Ti);
      physprop.Hint(1)=h(1);
      physprop.Hint(2)=h(2);
      physprop.Hint(3)=h(3);
   //calculate physical properties at HT- point
   s=rephtcalc(physprop.Hint,T(Ti),ini,inputpars,testqs,testspins,physprop);
   //save physical properties of HT-point
   if(s==0)++ini.nofstapoints;
   else {++ini.noffailedpoints;fprintf(stderr,"# Warning anisotropyit: femin positive ... no stable structure found at  T= %g K / Ha= %g Hb= %g Hc= %g  T\n",
                 physprop.T,h(1),h(2),h(3));}
if(Ti==1)fprintf(fout,"%6.3f  %6.3f  %6.3f  %6.3f   %6.3f %6.3f %6.3f   %6.3f   %6.3f   %6.3f %6.3f %6.3f %6.3f\n",
           phi*180/PI,theta*180/PI,T(Ti),H,h(1),h(2),h(3),theta*180/PI,Norm(physprop.m),physprop.m(1),physprop.m(2),physprop.m(3),physprop.m*h/Norm(h));  
   ++ct;mpoly(Ti)+=physprop.m*h/Norm(h);
print_time_estimate_until_end(16/(ct*dtheta*dtheta)-1,"anisotropyit");
       
}
 }} 
 mpoly/=ct;fprintf(stdout,"#\n#1      2            3 \n#T(K) H(Tesla) Mpolycrystal(muB/ion) \n");
for(int Ti=1;Ti<=Tsteps;++Ti){
fprintf(stdout," %6.3f %6.3f %6.3f \n",T(Ti),H,mpoly(Ti));
fprintf(fout,"# T= %6.3f  K Hexternal= %6.3f Tesla Mpolycrystal=%6.3f \n",T(Ti),H,mpoly(Ti));
}
}

   std::cout << "#\n#!nofHTpoints=" << ini.nofstapoints << "H-T points  successfully calculated" << std::endl;
   std::cout << "#!noffailedpoints=" << ini.noffailedpoints << "H-T points in phasediagram failed to converge " << std::endl;
   std::cout << "#!fecalc - free energy calculation was attempted noffecalccalls=" << ini.nofcalls << "times"  << std::endl;
   std::cout << "#!fecalc - free energy calculation was successful at noffecalcsuccess=" << ini.successrate << "times"  << std::endl;
   std::cout << "#!fecalc - free energy diverged maxnofloopsDIV=" << ini.nofmaxloopDIV << " times because maxnofloops was reached" << std::endl;
   std::cout << "#!fecalc - free energy diverged maxspinchangeDIV=" << ini.nofmaxspinchangeDIV << " times because maxspinchange was reached" << std::endl;

#ifdef _THREADS
std::cout << "#! nofthreads= " << nofthreads << " threads were used in parallel processing " << std::endl;
for (int ithread=0; ithread<nofthreads; ithread++) delete tin[ithread];
#else
std::cout << "# anisotropy was compiled without parallel processing option " << std::endl;
#endif
} // do_sipffile




fclose(fout);
//  testspins.save(filemode);testqs.save(filemode);
   printf("#RESULTS saved in directory ./results/  - files: anisotropy.out\n");
   double cpu_duration = (std::clock() - startcputime) / (double)CLOCKS_PER_SEC;
   std::cout << "#! Finished in cputime=" << cpu_duration << " seconds [CPU Clock] " << std::endl;
   
   fprintf(stderr,"#**********************************************\n");
   fprintf(stderr,"#          End of Program anisotropy\n");
   fprintf(stderr,"#**********************************************\n");

return(0);
}

