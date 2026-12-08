#if defined (__MOREAPPLE__)
#else
// --------------------------------------------------------------------------------------------------------------- //
// Converts a Matrix into a sparse Matrix
// --------------------------------------------------------------------------------------------------------------- //
sMat<double> M2mat(Matrix & M)
{int  m=M.Rhi()-M.Rlo()+1;
 int n=M.Chi()-M.Clo()+1;
   int i,j;
   sMat<double> retval(m,n);
   for(j=0; j<n; j++)
      for(i=0; i<m; i++)
         if(fabs(M(i+M.Rlo(),j+M.Clo()))>DBL_EPSILON*1000) retval(i,j) = M(i+M.Rlo(),j+M.Clo());
   return retval;
}
#endif

void checkini(inipar & ini)
{struct stat filestatus;
 static time_t last_modify_time;
 static int washere=0;
 int loaderr;
  errno = 0;

  if (stat(ini.savfilename,&filestatus)!=0)
    {fprintf (stderr, "Error checking mcphas.ini: Couldn't read status of file %s: %s\n",
              ini.savfilename, strerror (errno));exit (EXIT_FAILURE);
     }

  if(washere==0){washere=1;last_modify_time=filestatus.st_mtime;}
  
   
    if (filestatus.st_mtime!=last_modify_time) //check if file has been modified
    {again:
     last_modify_time=filestatus.st_mtime;
     fprintf(stdout,"mcphas.ini has been modified - reading new mcphas.ini\n");
      sleep(1000);
      loaderr=ini.load();
      if(ini.exit_mcphas==1)
        {if(ini.testspins!=NULL)(*ini.testspins).save(filemode);  //exit normally
         if(ini.testqs!=NULL)(*ini.testqs).save(filemode);
         ini.finish_mcphas();
#ifdef _THREADS
 for (int ithread=0; ithread<ini.nofthreads; ithread++) delete tin[ithread];
#endif
   fprintf(stderr,"**********************************************\n");
   fprintf(stderr,"          End of Program %s\n",ini.program);
   fprintf(stderr," reference: M. Rotter JMMM 272-276 (2004) 481\n");
   fprintf(stderr,"**********************************************\n");
         exit(0);
      }

      while(ini.pause_mcphas==1||loaderr==1) // wait until pause button is released and no loaderror occurs
       {fprintf(stdout,"Pausing ...\n");
        while(filestatus.st_mtime==last_modify_time)  //wait until filestatus changes again
          {sleep(1);
            if (stat(ini.savfilename,&filestatus)!=0)
               {fprintf (stderr, "Error checking file mcphas.ini: Couldn't read status of file %s: %s\n",
                ini.savfilename, strerror (errno));exit (EXIT_FAILURE);
               }
          }
	goto again;  
       }
       

    }
}

/*****************************************************************************/
// here the free energy is calculated for a given (initial) spinconfiguration
// using the meanfield algorithm / Monte Carlo 

double evalfe(double & U,double & Eelastic,Vector & sigma,spincf & sps,mfcf & mf,inipar & ini, par & inputpars,double & T, Vector * lnzi, Vector * ui, physproperties * physprop=NULL)
// calculate free energy fe and energy u
{ Vector d1(1,inputpars.cs.nofcomponents),meanfield(1,inputpars.cs.nofcomponents);
int i,j,k,l,alp,s;double fe,Estress=0;
 fe=0;U=0; // initialize fe and u
if(physprop!=NULL)
{(*physprop).Hs=0;
 (*physprop).Fs=0;
 (*physprop).Ecorrs=0;
 (*physprop).Ecorrsa*=0;
 (*physprop).E2ion=0;
 
/*
Vector Hs;  //  energy expectation values of  single ion Hamiltonian <H(s)>  
            // i.e. vector 1-nofatoms: energy expectation values without mean field energy, 
           // i.e. us+sum_{\alpha=1,..,nofcomponents} H^s_{\alpha}*<I^s_{\alpha}>,
           //  (us = U returned by Icalc)
Vector Fs;  //  free energy of  single ion Hamiltonian <H(s)>  
            // i.e. vector 1-nofatoms: free energy for single ion without mean field energy, 
           // i.e. -kTlnzs+sum_{\alpha=1,..,nofcomponents} H^s_{\alpha}*<I^s_{\alpha}>
           //   =-kTlnzs+2E_{corr}^s,
           //  (lnzs is lnz returned by Icalc)
Vector Ecorrs; // correction term 0.5* sum_{\alpha=1,..,nofcomponents} H^s_{\alpha}*<I^s_{\alpha}>         
Matrix Ecorrsa; // individual corrections for each component, i.e. 0.5* H^s_{\alpha}*<I^s_{\alpha}> 
double E2ion; // energy of bilinear interactions from table in mcphas.j
                 // =-sum_s Ecorrs(s)
*/


}

for (i=1;i<=sps.na();++i){for (j=1;j<=sps.nb();++j){for (k=1;k<=sps.nc();++k)
{s=sps.in(i,j,k);
 for(l=1;l<=inputpars.cs.nofatoms;++l)
 {fe-=KB*T*lnzi[s][l];// sum up contributions from each ion
  if(T==0)fe+=lnzi[s][l]; // for MC just sum lnzi
  U+=ui[s][l];
  if(physprop!=NULL){(*physprop).Hs(l)+=ui[s][l];(*physprop).Fs(l)-=KB*T*lnzi[s][l];}
  
// correction term
  for(alp=1;alp<=inputpars.cs.nofcomponents;++alp)
   {d1[alp]=sps.m(i,j,k)[inputpars.cs.nofcomponents*(l-1)+alp];
  meanfield[alp]=mf.mf(i,j,k)[inputpars.cs.nofcomponents*(l-1)+alp];
   if(physprop!=NULL){(*physprop).Ecorrsa(l,alp)+=0.5*d1[alp]*meanfield[alp];
                     }
   }
 
// add correction term
  fe+=0.5*(meanfield*d1);
  U+=0.5*(meanfield*d1);
//if(l==6)fprintf(stdout,"ui(%i,%i)=%12.12g + corr= %12.12g \n",s,l,ui[s][l],ui[s][l]+0.5*(meanfield*d1));
 // printf ("Hi=%g Hj=%g Hk=%g ma=%g mb=%g mc=%g \n", meanfield[1], meanfield[2], meanfield[3], d1[1], d1[2], d1[3]);
 } // l
}}} // ijk
// add correction term o Hs and Es to get single ion energy without bilinear contribution
if(physprop!=NULL){(*physprop).Ecorrsa/=(double)sps.n();(*physprop).Hs/=(double)sps.n();(*physprop).Fs/=(double)sps.n();
  for(l=1;l<=inputpars.cs.nofatoms;++l){
   for(alp=1;alp<=inputpars.cs.nofcomponents;++alp)(*physprop).Ecorrs(l)+=(*physprop).Ecorrsa(l,alp);
         (*physprop).Hs(l)+=2*(*physprop).Ecorrs(l);
         (*physprop).Fs(l)+=2*(*physprop).Ecorrs(l);
         (*physprop).E2ion-=(*physprop).Ecorrs(l);
                                       }
                  }

fe/=(double)sps.n(); //normalise to primitiv crystal unit cell
U/=(double)sps.n();//fprintf(stdout,"hello fe=%g\n",fe);
if(ini.doeps){ //  magnetoelastic energy
               //  (was included in correction term (Eelastic (1)) but should be fully considered)
               // factor 0.5 removed 6.12.2026 MR for consistency
               //fe-=0.5*sps.epsilon*mf.epsmf;
               //U-=0.5*sps.epsilon*mf.epsmf; 
               fe-=sps.epsilon*mf.epsmf;
               U-=sps.epsilon*mf.epsmf; 

              Eelastic=0.5*sps.epsilon*inputpars.Cel*sps.epsilon;// (Eelastic)
              fe+=Eelastic;U+=Eelastic; // add elastic energy (1)
              
              
               // add external stress energy
               Estress=-sps.epsilon*sigma;
               fe+=Estress;
               U+=Estress;


              }  //add strain energy 

fe/=sps.nofatoms; //normalise to meV/ion (ion=subsystem)
U/=sps.nofatoms;
Eelastic/=sps.nofatoms;
if(physprop!=NULL){(*physprop).E2ion/=sps.nofatoms;
                   (*physprop).Estress=Estress/sps.nofatoms;}
return fe;
 }


void corrfunc(Matrix & jj,int &  n, int & l,par & inputpars,spincf & sps)
// jj a nofcomponents x nofcomponents Matrix
// l ... sublattic (atom) index
// n ... neighbour number in neighbour list
{int i,j,k,i1,j1,k1,l1,i2,j2; Vector xyz(1,3);Vector d(1,3);Vector d_rint(1,3);div_t result;
      //calculate spincorrelation function of neighbour n of sublattice l
     l1=(*inputpars.jjj[l]).sublattice[n];  // ... yes, this is the sublattice of the neighbour
xyz=(*inputpars.jjj[l]).dn[n]+(*inputpars.jjj[l]).xyz-(*inputpars.jjj[l1]).xyz; 
							// ---> xyz is then integer denoting
							// difference vector of abc lattice unit cells
                                                        // changed 22.9.2024 MR !!!
    // 1. transform xyz to primitive lattice
     d=inputpars.rez*(const Vector&)xyz;
jj=0;
     for (i=1;i<=3;++i)d_rint(i)=rint(d(i)); //round relative position to integer numbers to correct small numerical errors

     // go through magnetic unit cell and sum up the contribution of every atom
      for(i=1;i<=sps.na();++i){for(j=1;j<=sps.nb();++j){for(k=1;k<=sps.nc();++k){
         // now we are at atom ijk of sublattice l: the spin is  sps.m(i,j,k)(1..3+3*(l-1))
	 // which i1 j1 k1 l1 is the neighbour in distance d ?
	
	i1=i+(int)(d_rint(1));
	j1=j+(int)(d_rint(2));
	k1=k+(int)(d_rint(3));
        while (i1<=0) {i1+=sps.na();}result=div(i1,sps.na());i1=result.rem;
        while (j1<=0) {j1+=sps.nb();}result=div(j1,sps.nb());j1=result.rem;
        while (k1<=0) {k1+=sps.nc();}result=div(k1,sps.nc());k1=result.rem;
        result=div(i1,sps.na());i1=result.rem; if(i1==0)i1=sps.na();
        result=div(j1,sps.nb());j1=result.rem; if(j1==0)j1=sps.nb();
        result=div(k1,sps.nc());k1=result.rem; if(k1==0)k1=sps.nc();

	// sum up correlation function
           for(i2=1;i2<=inputpars.cs.nofcomponents;++i2)
                {
//jj(i2+inputpars.cs.nofcomponents*inputpars.cs.nofcomponents*(l-1))+=
jj(i2,i2)+=
	        (sps.m(i,j,k)(i2+inputpars.cs.nofcomponents*(l-1)))*
		(sps.m(i1,j1,k1)(i2+inputpars.cs.nofcomponents*(l1-1))); //<JaJa>,<JbJb> ...
               }
           //    k2=inputpars.cs.nofcomponents;
           for(i2=1;i2<=inputpars.cs.nofcomponents-1;++i2)
              {for(j2=i2+1;j2<=inputpars.cs.nofcomponents;++j2)
                        {//++k2;
//jj(k2+inputpars.cs.nofcomponents*inputpars.cs.nofcomponents*(l-1))+=
jj(i2,j2)+=
			 (sps.m(i,j,k)(i2+inputpars.cs.nofcomponents*(l-1)))*
			 (sps.m(i1,j1,k1)(j2+inputpars.cs.nofcomponents*(l1-1))); //<JaJb>
			//++k2;
//jj(k2+inputpars.cs.nofcomponents*inputpars.cs.nofcomponents*(l-1))+=
jj(j2,i2)+=
			 (sps.m(i,j,k)(j2+inputpars.cs.nofcomponents*(l-1)))*
			 (sps.m(i1,j1,k1)(i2+inputpars.cs.nofcomponents*(l1-1))); //<JbJa>
			}
	      }
      }}} // divide by number of basis sets in magnetic unit cell
jj/=sps.n();
 }




#if defined (__MOREAPPLE__)
void calc_mfijk(Vector & m,spincf & sps,int & i,int & j,int& k,int & exstr,inipar & ini,int & sdim,Matrix & GG, sparse_matrix_double ** JS,
         par & inputpars,int & diagonalexchange,int ll=0)
#else
void calc_mfijk(Vector & m,spincf & sps,int & i,int & j,int& k,int & exstr,inipar & ini,int & sdim,Matrix & GG, sMat<double> ** JS,
         par & inputpars,int & diagonalexchange,int ll=0)
#endif
// calculates mean fields m for crystal unit cell ijk in supercell from spins (and strains) in sps
// input: ijk  indices of primitive unit cell in supercell
//        extstr ... 0,1 indicating if exchange striction is to be calculated
//        sdim
//        GG ....  magnetoelastic coupling coefficients
//        JS ..... coupling matrix
//        sps ...  spins (<I1> <I2> ...)
//        ll  .... if nonzero do only calculate mean field for  ion  number ll in primitive unit cell. 
// output:  m   .. mean field vector
{int di,dj,dk,l;if(ll>0){ // only clear the specific meanfield for atom ll
                          int lm1m3=inputpars.cs.nofcomponents*(ll-1);
                        for(int m1=1;m1<=inputpars.cs.nofcomponents;++m1){m(lm1m3+m1)=0;}
                        } 
   else{m=0;}

  // loop all primitive unit cells in supercell
   for (int i1=1;i1<=sps.na();++i1){if (i1>=i){di=i1-i;}else{di=sps.na()-i+i1;}
                               for (int j1=1;j1<=sps.nb();++j1){if (j1>=j){dj=j1-j;}else{dj=sps.nb()-j+j1;}
			                                    for (int k1=1;k1<=sps.nc();++k1){if (k1>=k){dk=k1-k;}else{dk=sps.nc()-k+k1;}

    l=sps.in(di,dj,dk);//di dj dk range from 0 to to sps.na()-1,sps.nb()-1,sps.nc()-1 !!!!
                       // and index a difference between crystal unit cell positions in the
                       // magnetic supercell

////      if(r==1){fprintf(stdout,"l=%i di=%i dj=%i dk=%i\n",l,di,dj,dk);    myPrintMatrix(stdout,JS[l]);getchar();}
if(ll>0){int lm1m3=inputpars.cs.nofcomponents*(ll-1);
     // only do one atom and not all
    // here the contribution of the crystal unit cell i1 j1 k1 (i1,j1,k1 indicate the
     // position of the crystal unit cell in the magnetic supercell) to the mean field
     // of the crystal unit cell i j k is calculated by one matrix multiplication
        JS[l][ll-1].matrix_vector_product_dense(&sps.m(i1,j1,k1)[1],&m[1+lm1m3]);// Multiplies the dense std::vector sps.m by 
                                    // the sparse matrix and adds the result to the dense vector m,
     if(exstr>0&&ini.linepsjj==0){for(int bb=1;bb<=6;++bb)
            JS[l+(sdim+2)*bb][ll-1].matrix_vector_product_dense(&sps.m(i1,j1,k1)[1],&m[1+lm1m3],sps.epsilon(bb));
            }     
     /*
     for(int m0=1;m0<=inputpars.cs.nofcomponents;++m0)
          for(int m1=1;m1<=inputpars.cs.nofatoms*inputpars.cs.nofcomponents;++m1)
             {m(lm1m3+m0)+=JS[l][ll-1](m0,m1)*sps.m(i1,j1,k1)(m1);
            if(exstr>0&&ini.linepsjj==0){for(int bb=1;bb<=6;++bb)
              m(lm1m3+m0)+=JS[l+(sdim+2)*bb][ll-1](m0,m1)*sps.epsilon(bb)*sps.m(i1,j1,k1)(m1);
            }}
      */
     
}else{ //do all atoms
     // here the contribution of the crystal unit cell i1 j1 k1 (i1,j1,k1 indicate the
     // position of the crystal unit cell in the magnetic supercell) to the mean field
     // of the crystal unit cell i j k is calculated by one matrix multiplication
     for(int ln=0;ln<inputpars.cs.nofatoms;++ln){int lm1m3=inputpars.cs.nofcomponents*ln;
     JS[l][ln].matrix_vector_product_dense(&sps.m(i1,j1,k1)[1],&m[1+lm1m3]);// Multiplies the dense std::vector v by 
                                    // the sparse matrix and adds the result to the dense vector w,
     if(exstr>0&&ini.linepsjj==0){for(int bb=1;bb<=6;++bb)
            JS[l+(sdim+2)*bb][ln].matrix_vector_product_dense(&sps.m(i1,j1,k1)[1],&m[1+lm1m3],sps.epsilon(bb));
            }
/*     Vector mm(1,inputpars.cs.nofcomponents);

     mm=JS[l][ln]*(const Vector&)sps.m(i1,j1,k1);
     
     if(exstr>0&&ini.linepsjj==0){for(int bb=1;bb<=6;++bb)
            mm+=JS[l+(sdim+2)*bb][ln]*sps.epsilon(bb)*(const Vector&)sps.m(i1,j1,k1);
            }
     for(int m0=1;  m0<=inputpars.cs.nofcomponents;++m0)m(lm1m3+m0)+=mm(m0);
*/
                                                 }
 }
    }}}
  if(ini.doeps&&ini.linepscf==0){m+=sps.epsilon*GG;}
}

void calc_spsijk(Vector & m,mfcf & mf,int & i,int & j,int & k,par & inputpars,double & T,Vector & Hint,
 Vector * lnzi,Vector * ui,int &  s,int &  ss,ComplexMatrix **Icalcpars,ComplexVector **stat=NULL)
{  Vector d1(1,inputpars.cs.nofcomponents);
    Vector moment(1,inputpars.cs.nofcomponents);
  for(int l=1;l<=inputpars.cs.nofatoms;++l)
  {int lm1m3;
   lm1m3=inputpars.cs.nofcomponents*(l-1);
   for(int m1=1;m1<=inputpars.cs.nofcomponents;++m1)
   {d1[m1]=mf.mf(i,j,k)[lm1m3+m1];}
if(stat==NULL)
 (*inputpars.jjj[l]).Icalc(moment,T,d1,Hint,lnzi[s][l],ui[s][l],(*Icalcpars[inputpars.cs.nofatoms*ss+l-1]));
else
 (*inputpars.jjj[l]).Icalc(moment,T,d1,Hint,lnzi[s][l],ui[s][l],(*Icalcpars[inputpars.cs.nofatoms*ss+l-1]),stat[l]);
   if(isnan(ui[s][l])){fprintf (stderr, "Icalc returns ui=nan for s=%i l=%i\n",s,l);exit (EXIT_FAILURE);}
   if(isnan(lnzi[s][l])){fprintf (stderr, "calc_spsijk: Icalc returns lnzi=nan for s=%i l=%i\n",s,l);exit (EXIT_FAILURE);}
   for(int m1=1;m1<=inputpars.cs.nofcomponents;++m1)
   {m(lm1m3+m1)=moment[m1];}
  }
}


double fecalc(double & U, double & Eelastic, int & r,double & spinchange,Vector & Happ,double T,inipar & ini,par & inputpars,
             spincf & sps,mfcf & mf,physproperties * physprops)
{/*on input:
    T		Temperature[K]
    Happ	Vector of applied magnetic field [T] in ijk coordinates
                if ini.demag=0 applied field is internal field in the sample
                if ini.demag=1 applied field is external field and internal field
                               will be refined according to calculated magnetization
                               (and stored in physprops if present)
    inputpars	exchange and other parameters
    sps		initial spinconfiguration
    testspins	all other testspinconfigurations
  on return:
    returns free energy[meV]
    sps		selfconsistently stabilized spinconfiguration (may be different
		from initial spinconfiguration)
    u		magnetic energy[meV]

 */

Vector Hint(1,Happ.Hi());Hint=Happ;
//if (ini.verbose==1){fprintf(stderr,"f");fflush(stderr);}
 double fe,dE; // free energy
 Matrix GG(1,6,1,inputpars.cs.nofcomponents*inputpars.cs.nofatoms);
 Vector sigma(1,6); // external stress tensor in Voigt notation and units meV/pVol
 Vector diff(1,inputpars.cs.nofcomponents*inputpars.cs.nofatoms),d(1,3),d_rint(1,3),xyz(1,3),xyz_rint(1,3);// some vector
 Vector meanfield(1,inputpars.cs.nofcomponents);
                 Matrix II(1,inputpars.cs.nofcomponents,1,inputpars.cs.nofcomponents);
//Matrix III(1,3,1,3);Vector dn(1,3);int sl;

 char text[MAXNOFCHARINLINE];char outfilename [MAXNOFCHARINLINE]; // some text variable
 int i,j,k,l,s,sdim,m,n,m1;
 r=0;
 div_t result; // some modulo variable
 float    sta=1000000; // initial value of standard deviation
 float staold=2000000;
 float bigstep;
 float smallstep;
 int slowct=10;
 float stepratio=1.0;
  #ifdef _THREADS
  MUTEX_LOCK (&mutex_ini_nofcalls);
  #endif
 ++ini.nofcalls;
  #ifdef _THREADS
  MUTEX_UNLOCK (&mutex_ini_nofcalls);
  #endif
 spinchange=0; // initial value of spinchange
 int na=sps.na(),nb=sps.nb(),nc=sps.nc();
 sdim=sps.in(na,nb,nc); // dimension of spinconfigurations
 Vector  * lnzi; lnzi=new Vector [sdim+2];for(i=0;i<=sdim+1;++i){lnzi[i]=Vector(1,inputpars.cs.nofatoms);lnzi[i]=0;} // partition sum for every atom
 Vector  * ui; ui=new Vector [sdim+2];for(i=0;i<=sdim+1;++i){ui[i]=Vector(1,inputpars.cs.nofatoms);ui[i]=0;} // magnetic energy for every atom
 ComplexMatrix ** Icalcpars;Icalcpars=new ComplexMatrix*[inputpars.cs.nofatoms*sdim+2];

// for each ion in the supercell make a copy of the parstorage matrix 
 for (i=1;i<=sps.na();++i)for(j=1;j<=sps.nb();++j)for(k=1;k<=sps.nc();++k)
 for (l=1;l<=inputpars.cs.nofatoms;++l)
 {int im1=i-1,jm1=j-1,km1=k-1;
  Icalcpars[inputpars.cs.nofatoms*sps.in(im1,jm1,km1)+l-1]=
    new ComplexMatrix((*inputpars.jjj[l]).Icalc_parstorage.Rlo(),
                      (*inputpars.jjj[l]).Icalc_parstorage.Rhi(),
                      (*inputpars.jjj[l]).Icalc_parstorage.Clo(),
                      (*inputpars.jjj[l]).Icalc_parstorage.Chi());


  (*Icalcpars[inputpars.cs.nofatoms*sps.in(im1,jm1,km1)+l-1])=(*inputpars.jjj[l]).Icalc_parstorage;
//if((*Icalcpars[inputpars.cs.nofatoms*sps.in(im1,jm1,km1)+l-1])!=(*inputpars.jjj[l]).Icalc_parstorage)
// {printf("error in matrix copy\n");exit(1);}

  }

 int diagonalexchange=1;
 FILE * fout;
 time_t time_of_last_output=0;
 spincf  spsold(sps.na(),sps.nb(),sps.nc(),inputpars.cs.nofatoms,inputpars.cs.nofcomponents); // spinconf variable to store old sps
 mfcf  mfold(mf.na(),mf.nb(),mf.nc(),inputpars.cs.nofatoms,inputpars.cs.nofcomponents); // spinconf variable to store old mf
// initialize mfold with large number
  na=mfold.na();nb=mfold.nb();nc=mfold.nc();
   for(s=0;s<=mfold.in(na,nb,nc);++s){ mfold.mi(s)=1000;}
   
 spsold=sps;
if(ini.doeps){ // set coupling matrix 
              for(i=1;i<=6;++i)
              for(l=1;l<=inputpars.cs.nofatoms;++l)
               for(m=1;m<=inputpars.cs.nofcomponents;++m)
                GG(i,(l-1)*inputpars.cs.nofcomponents+m)=(*(*inputpars.jjj[l]).G)(i,m);
             // invert elastic constants 
              //printf("#Inverting Elastic Constants Matrix\n");
               inputpars.CelInv=inputpars.Cel.Inverse();
                         
             // initialize epsilon mean field to zero
               mf.epsmf=0;

             // set stress tensor in units of meV/primitive unit Cell, i.e. convert input strain s1-s6 from GPa to meV/pVol
             // 1GPa=1e+9Pa=1e+9J/m^3
             // 1meV= 1.60218e-22 J
             // 1 A= 1e-10 m
             // 1meV/pVol=1.60218e-22 J/A^3 x  A^3/pVol = 1.60218e+8  J/m^3 x  A^3/pVol = 1.60218e-1 GPa x  A^3/pVol
             for(i=1;i<=6;++i)sigma(i)=Happ(6+i);
             sigma*=inputpars.cs.pVol()/1.60218e-1;

             }

// --------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------
// coupling coefficients JS[](a-c) calculation  --------------------------------------------
// --------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------
// for (r=0;r<=sdim;++r)
//if (ini.verbose==1){fprintf(stderr,"c");fflush(stderr);}

int exstr=0;if(ini.ipx!=NULL||ini.ipeps1!=NULL){exstr=6;}
            
 Matrix ** JJ; JJ= new Matrix *[(sdim+2)*(1+exstr)];   if (JJ == NULL){fprintf (stderr, "Out of memory\n");exit (EXIT_FAILURE);}
 
 for(i=0;i<(sdim+2)*(1+exstr);++i){JJ[i]= new Matrix[inputpars.cs.nofatoms];if (JJ[i] == NULL){fprintf (stderr, "Out of memory\n");exit (EXIT_FAILURE);} 
for(int ln=0;ln<inputpars.cs.nofatoms;++ln){
JJ[i][ln]=Matrix(1,inputpars.cs.nofcomponents,1,inputpars.cs.nofcomponents*inputpars.cs.nofatoms);
//JJ[i][ln]=0; // this does not work ... 
//clear JJ(j,...) elementwise
for(int m0=1;m0<=inputpars.cs.nofcomponents;++m0)
 for(int m1=1;m1<=inputpars.cs.nofcomponents*inputpars.cs.nofatoms;++m1)JJ[i][ln](m0,m1)=0;
}} // coupling coeff.variable
 Matrix maglat(1,3,1,3),magrez(1,3,1,3); double maglattvol;
  if(ini.include_cd){maglat=inputpars.cs.prim_unitcell_ijk();
                     for(int i=1;i<=3;++i){ 
                     maglat(i,1)*=sps.na();
                     maglat(i,2)*=sps.nb();
                     maglat(i,3)*=sps.nc();
                     }
                     maglattvol=maglat.Column(1)*crossp(maglat.Column(2),maglat.Column(3));
                     magrez= rezcalc(maglat);// calculate reciprocal lattice as columns in rez from real lattice columns in MAtrix r
                    }

 for(m=1;m<=inputpars.cs.nofatoms;++m)
   {if ((*inputpars.jjj[m]).diagonalexchange==0){diagonalexchange=0;} // if any ion has anisotropic exchange - calculate anisotropic
    if(exstr>0){if(ini.ipx!=NULL){if ((*(*ini.ipx).jjj[m]).diagonalexchange==0){diagonalexchange=0;}}
                if(ini.ipy!=NULL){if ((*(*ini.ipy).jjj[m]).diagonalexchange==0){diagonalexchange=0;}}
                if(ini.ipz!=NULL){if ((*(*ini.ipz).jjj[m]).diagonalexchange==0){diagonalexchange=0;}}
                if(ini.ipeps1!=NULL){if ((*(*ini.ipeps1).jjj[m]).diagonalexchange==0){diagonalexchange=0;}}
                if(ini.ipeps2!=NULL){if ((*(*ini.ipeps2).jjj[m]).diagonalexchange==0){diagonalexchange=0;}}
                if(ini.ipeps3!=NULL){if ((*(*ini.ipeps3).jjj[m]).diagonalexchange==0){diagonalexchange=0;}}
                if(ini.ipeps4!=NULL){if ((*(*ini.ipeps4).jjj[m]).diagonalexchange==0){diagonalexchange=0;}}
                if(ini.ipeps5!=NULL){if ((*(*ini.ipeps5).jjj[m]).diagonalexchange==0){diagonalexchange=0;}}
                if(ini.ipeps6!=NULL){if ((*(*ini.ipeps6).jjj[m]).diagonalexchange==0){diagonalexchange=0;}}
                }

        // cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
        if(ini.include_cd&&(*inputpars.jjj[m]).gJ!=0)  // BOWDEN CLASSICAL DIPOLE INTERACTION
         {Matrix cd(1,3,1,3);diagonalexchange=0;
                int cddim=3; if(inputpars.cs.nofcomponents<3)cddim=inputpars.cs.nofcomponents;
         Vector dA(1,3),dAB(1,3),dm(1,3),dl(1,3);bool deltaAB;
        // transform distance vector xyz to primitive lattice
         xyz=(*inputpars.jjj[m]).xyz;dm=inputpars.rez*(const Vector&)xyz;
          // here we divide one gJ by sps.n(), the number of primitive unit cells in the magnetic
          // supercell, because when calculating a supercell e.g. twice a primitive unit cell -
          // then in Bowden's equation (3) (5) index j will run over a "Bravais lattice", this will
          // in his sum then be twice as large as the original crystal - so to avoid an artificially
          // factor 2 too large dipolar field (because our crystal is not enlarged by describing it
          // using a supercell), we divide by the size of the supercell, i.e. sps.n()
         double gJdivn=(*inputpars.jjj[m]).gJ/sps.n();
           for(l=1;l<=inputpars.cs.nofatoms;++l)if((*inputpars.jjj[l]).gJ!=0){ // loop all atoms in magnetic unit cell
           xyz=(*inputpars.jjj[l]).xyz;dl=inputpars.rez*(const Vector&)xyz;

          dA(1)=dm(1)/sps.na();
          dA(2)=dm(2)/sps.nb();
          dA(3)=dm(3)/sps.nc();
             for(i=-sps.na()+1;i<sps.na();++i)for(j=-sps.nb()+1;j<sps.nb();++j)for(k=-sps.nc()+1;k<sps.nc();++k){
          dAB(1)=(dl(1)+i)/sps.na()-dA(1);
          dAB(2)=(dl(2)+j)/sps.nb()-dA(2);
          dAB(3)=(dl(3)+k)/sps.nc()-dA(3);
          if(i==0&&j==0&&k==0&&l==m)deltaAB=true;  else deltaAB=false;
          cd=DAB0(maglat,maglattvol,magrez, gJdivn, dAB, (*inputpars.jjj[l]).gJ, deltaAB);

           //for(int i1=1;i1<=sps.na();++i1)for(int j1=1;j1<=sps.nb();++j1)for(int k1=1;k1<=sps.nc();++k1){
          // how many times do we have this relative vector dAB - this depends on how large i is in
          // comparison to sps.na(), e.g. for sps.na()=5 we have i=2 1-3,2-4,3-5  esxactly 3 times
          // in general we have sps.na()-i terms for a direction, sps.nb()-j terms for b direction
          // and sps.nc()-k terms for c direction  ... thus instead of probing all i1 j1 k1 and i j k >=0 ...

         //   for(int i1=0;i1<sps.na();++i1)for(int j1=0;j1<sps.nb();++j1)for(int k1=0;k1<sps.nc();++k1)
              // s is determined from a vector rijk connecting the different crystal unit cells 
              //   int ri=i-i1; while(ri>=sps.na())ri-=sps.na();while(ri<0)ri+=sps.na();
               //  int rj=j-j1; while(rj>=sps.nb())rj-=sps.nb();while(rj<0)rj+=sps.nb();
               //  int rk=k-k1; while(rk>=sps.nc())rk-=sps.nc();while(rk<0)rk+=sps.nc();

           // .... we can also do a multiplications with factor mm 
           int ia=abs(i),ja=abs(j),ka=abs(k),mmm=(sps.na()-ia)*(sps.nb()-ja)*(sps.nc()-ka);
           int ip=i,jp=j,kp=k;
            if(ip<0)ip+=sps.na();
            if(jp<0)jp+=sps.nb();
            if(kp<0)kp+=sps.nc();

            s=sps.in(ip,jp,kp); //relative ijk range here from 0 to sps.na()-1,sps.nb()-1,sps.nc()-1 !!!!
                // sum up the contribution of the interaction parameter to the interaction matrix JJ[s] to be
                // used in the meanfield calculation below
        // check s 
        if(s>sdim){fprintf(stderr,"Error mcphas - s=%i > sdim = %i\n",s,sdim);exit(1);}
                for(int al=1;al<=cddim;++al)for(int be=1;be<=cddim;++be)
                  JJ[s][m-1](al,inputpars.cs.nofcomponents*(l-1)+be)+=mmm*cd(al,be);
        //   }
        }}
         } // ini.include_cd - BOWDEN CLASSICAL DIPOLE INTERACTION
         // cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   // jjjjjjjjjjjjjjjjjjjjjjjjjjjjj Two Ion Interactions mcphas.j jjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjj
    for(l=1;l<=(*inputpars.jjj[m]).paranz;++l)
    {//sum up l.th neighbour interaction of atom m
                                             // atom m = sublattice m
	n=(*inputpars.jjj[m]).sublattice[l]; // n set to sublattice of neighbor l

    // determine s (index of difference between crystal unit cells in the magnetic supercell)
    // start with calculating the difference vector xyz of origins of crystal unit cells
                   // bugfix GdVO3: sign of 2nd term changed and last term added 12.12.07
     xyz=(*inputpars.jjj[m]).dn[l]+(*inputpars.jjj[m]).xyz-(*inputpars.jjj[n]).xyz;
         // distance of neighbour l
                                    // xyz of sublattice m
                                                            // xyz of sublattice n

    // transform distance vector xyz to primitive lattice
     d=inputpars.rez*(const Vector&)xyz;

     for (i=1;i<=3;++i)d_rint(i)=rint(d(i)); //round relative position to integer numbers (to do
                                             // something sensible if not integer, i.e. if sublattice
					     // of neighbour has not been identified by par.cpp)

        i=(int)(d_rint(1));
	j=(int)(d_rint(2)); 
	k=(int)(d_rint(3));
        // here we have the difference between crystal unitc cells ijk in the magnetic
        // supercell given by the indices i j k: if they point out of the magnetic supercell
        // they are folded back into it in the next 3 lines: this is allowed  because it is
        // irrelevant for the mean field summation
        // where the neighbor actually sits, but only on which sublattice it sits...
        while (i<=0) {i+=sps.na();}result=div(i,sps.na());i=result.rem; // only distance is important ...
        while (j<=0) {j+=sps.nb();}result=div(j,sps.nb());j=result.rem;
        while (k<=0) {k+=sps.nc();}result=div(k,sps.nc());k=result.rem;
      // s is determined from a vector ijk connecting the different crystal unit cells
	s=sps.in(i,j,k); //ijk range here from 0 to sps.na()-1,sps.nb()-1,sps.nc()-1 !!!!
        //     myPrintMatrix(stdout,(*inputpars.jjj[m]).jij[l]);

	// sum up the contribution of the interaction parameter to the interaction matrix JJ[s] to be
        // used in the meanfield calculation below
	for(i=1;i<=inputpars.cs.nofcomponents;++i){for(j=1;j<=inputpars.cs.nofcomponents;++j){
	  JJ[s][m-1](i,inputpars.cs.nofcomponents*(n-1)+j)+=(*inputpars.jjj[m]).jij[l](i,j);

//remark: function par:jij(l) returns exchange constants (*inputpars.jjj[1]).jij[l](1-9)
        }}

    } // jjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjjj
 
/*if(m==1){
Matrix ff(JJ[0][0]); Matrix gg(ff);
printf("%i x% i x %i ",sps.na(),sps.nb(),sps.nc());
myPrintMatrix(gg,"j11");
         }
*/
// exstrictexstrictexstrictexstrict EXCHANGE STRICTION  mcphas.djdx djdy djdz djdeps1 djdep2 ... xxxxxxx xxxxxxx xxxxxxx xxxxxxx
if(exstr>0){int iparanz; 
         if(ini.ipx!=NULL){iparanz=(*(*ini.ipx).jjj[m]).paranz;}else{iparanz=(*(*ini.ipeps1).jjj[m]).paranz;}

        for(l=1;l<=iparanz;++l)
            {//sum up l.th neighbour interaction of atom m
                                                     // atom m = sublattice m
             if(ini.ipx!=NULL){
                n=(*(*ini.ipx).jjj[m]).sublattice[l]; // n set to sublattice of neighbor l

            // determine s (index of difference between crystal unit cells in the magnetic supercell)
            // start with calculating the difference vector xyz of origins of crystal unit cells
                           // bugfix GdVO3: sign of 2nd term changed and last term added 12.12.07
             xyz=(*(*ini.ipx).jjj[m]).dn[l]+(*(*ini.ipx).jjj[m]).xyz-(*(*ini.ipx).jjj[n]).xyz;
                            }else{
                n=(*(*ini.ipeps1).jjj[m]).sublattice[l]; // n set to sublattice of neighbor l

            // determine s (index of difference between crystal unit cells in the magnetic supercell)
            // start with calculating the difference vector xyz of origins of crystal unit cells
                           // bugfix GdVO3: sign of 2nd term changed and last term added 12.12.07
             xyz=(*(*ini.ipeps1).jjj[m]).dn[l]+(*(*ini.ipeps1).jjj[m]).xyz-(*(*ini.ipeps1).jjj[n]).xyz;
                            }
                 // distance of neighbour l
                                            // xyz of sublattice m
                                                                    // xyz of sublattice n

            // transform distance vector xyz to primitive lattice
             d=inputpars.rez*(const Vector&)xyz;

             for (i=1;i<=3;++i)d_rint(i)=rint(d(i)); //round relative position to integer numbers (to do
                                                     // something sensible if not integer, i.e. if sublattice
                                                     // of neighbour has not been identified by par.cpp)

                i=(int)(d_rint(1));
                j=(int)(d_rint(2));
                k=(int)(d_rint(3));
                // here we have the difference between crystal unitc cells ijk in the magnetic
                // supercell given by the indices i j k: if they point out of the magnetic supercell
                // they are folded back into it in the next 3 lines: this is allowed  because it is
                // irrelevant for the mean field summation
                // where the neighbor actually sits, but only on which sublattice it sits...
                while (i<=0) {i+=sps.na();}result=div(i,sps.na());i=result.rem; // only distance is important ...
                while (j<=0) {j+=sps.nb();}result=div(j,sps.nb());j=result.rem;
                while (k<=0) {k+=sps.nc();}result=div(k,sps.nc());k=result.rem;
              // s is determined from a vector ijk connecting the different crystal unit cells
                s=sps.in(i,j,k); //ijk range here from 0 to sps.na()-1,sps.nb()-1,sps.nc()-1 !!!!

                //     myPrintMatrix(stdout,(*inputpars.jjj[m]).jij[l]);

                // sum up the contribution of the interaction parameter to the interaction matrix JJ[s] to be
                // used in the meanfield calculation below
                for(i=1;i<=inputpars.cs.nofcomponents;++i){for(j=1;j<=inputpars.cs.nofcomponents;++j){

        // sum up exchange striction part dJalphabeta(ij)/dRalpha depsalphagamma Rijgamma/depsbeta
        // distance vector xyz (fractional lattice coordinates) transform to ijk system
        Vector Rij(1,3);dadbdc2ijk(Rij,xyz,inputpars.cs.abc);

        // beta = 1  (xx)
        if(ini.ipx!=NULL){JJ[s+(sdim+2)*1][m-1](i,inputpars.cs.nofcomponents*(n-1)+j)+=(*(*ini.ipx).jjj[m]).jij[l](i,j)*Rij(1);
                          }
        if(ini.ipeps1!=NULL){
        JJ[s+(sdim+2)*1][m-1](i,inputpars.cs.nofcomponents*(n-1)+j)+=(*(*ini.ipeps1).jjj[m]).jij[l](i,j);
                            }
        // beta =2 (yy)
        if(ini.ipy!=NULL){JJ[s+(sdim+2)*2][m-1](i,inputpars.cs.nofcomponents*(n-1)+j)+=(*(*ini.ipy).jjj[m]).jij[l](i,j)*Rij(2);
                            }
        if(ini.ipeps2!=NULL){
        JJ[s+(sdim+2)*2][m-1](i,inputpars.cs.nofcomponents*(n-1)+j)+=(*(*ini.ipeps2).jjj[m]).jij[l](i,j);
                            }


        // beta =3 (zz)
        if(ini.ipz!=NULL){JJ[s+(sdim+2)*3][m-1](i,inputpars.cs.nofcomponents*(n-1)+j)+=(*(*ini.ipz).jjj[m]).jij[l](i,j)*Rij(3);
                         }
        if(ini.ipeps3!=NULL){
        JJ[s+(sdim+2)*3][m-1](i,inputpars.cs.nofcomponents*(n-1)+j)+=(*(*ini.ipeps3).jjj[m]).jij[l](i,j);
                            }
        // beta =4 (2yz=2zy)
        if(ini.ipy!=NULL){JJ[s+(sdim+2)*4][m-1](i,inputpars.cs.nofcomponents*(n-1)+j)+=0.5*(*(*ini.ipy).jjj[m]).jij[l](i,j)*Rij(3);
                            }
        if(ini.ipz!=NULL){JJ[s+(sdim+2)*4][m-1](i,inputpars.cs.nofcomponents*(n-1)+j)+=0.5*(*(*ini.ipz).jjj[m]).jij[l](i,j)*Rij(2);
                            }
        if(ini.ipeps4!=NULL){
        JJ[s+(sdim+2)*4][m-1](i,inputpars.cs.nofcomponents*(n-1)+j)+=(*(*ini.ipeps4).jjj[m]).jij[l](i,j);
                            }

        // beta =5 (2xz=2zx)
        if(ini.ipx!=NULL){JJ[s+(sdim+2)*5][m-1](i,inputpars.cs.nofcomponents*(n-1)+j)+=0.5*(*(*ini.ipx).jjj[m]).jij[l](i,j)*Rij(3);
                            }
        if(ini.ipz!=NULL){JJ[s+(sdim+2)*5][m-1](i,inputpars.cs.nofcomponents*(n-1)+j)+=0.5*(*(*ini.ipz).jjj[m]).jij[l](i,j)*Rij(1);
                            }
        if(ini.ipeps5!=NULL){
        JJ[s+(sdim+2)*5][m-1](i,inputpars.cs.nofcomponents*(n-1)+j)+=(*(*ini.ipeps5).jjj[m]).jij[l](i,j);
                            }

        // beta =6 (2xy=2yx)
        if(ini.ipx!=NULL){JJ[s+(sdim+2)*6][m-1](i,inputpars.cs.nofcomponents*(n-1)+j)+=0.5*(*(*ini.ipx).jjj[m]).jij[l](i,j)*Rij(2);
                            }
        if(ini.ipy!=NULL){JJ[s+(sdim+2)*6][m-1](i,inputpars.cs.nofcomponents*(n-1)+j)+=0.5*(*(*ini.ipy).jjj[m]).jij[l](i,j)*Rij(1);
                            }
        if(ini.ipeps6!=NULL){
        JJ[s+(sdim+2)*6][m-1](i,inputpars.cs.nofcomponents*(n-1)+j)+=(*(*ini.ipeps6).jjj[m]).jij[l](i,j);
                            }


        //remark: function par:jij(l) returns exchange constants (*inputpars.jjj[1]).jij[l](1-9)
                }}

            }  

  }          
// exstrictexstrictexstrict EXCHANGE STRICTION exstrictexstrictexstrictexstrictexstrict

   } // for m loop nofatoms
//if (ini.verbose==1){fprintf(stderr,"s");fflush(stderr);}

// Transform Coupling Coefficients into sparse matrix sMat:
sMat<double> ** JS; JS= new sMat <double> *[(sdim+2)*(1+exstr)];   if (JS == NULL){fprintf (stderr, "Out of memory\n");exit (EXIT_FAILURE);}
 
 for(i=0;i<(sdim+2)*(1+exstr);++i){JS[i]= new sMat <double>[inputpars.cs.nofatoms];if (JS[i] == NULL){fprintf (stderr, "Out of memory\n");exit (EXIT_FAILURE);} 
for(int ln=0;ln<inputpars.cs.nofatoms;++ln){
JS[i][ln]=M2mat(JJ[i][ln]);
//printf("%i %i",i,ln);
//myPrintMatrix(JJ[i][ln],"in");
//cout << JS[i][ln].display_full() << endl;
 } delete []JJ[i];
}
//if (ini.verbose==1){fprintf(stderr,"t");fflush(stderr);}
 delete []JJ;

//printf("coupling coefficients JS ready\n");
// --------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------
// coupling coefficients JS[](a-c) ready  --------------------------------------------
// --------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------
double Mfact=9.274010*1.25663706127/inputpars.cs.pVol(); // total moment per unit cell (muB)
           // muB=9.274010e-24 J/Tesla
           // mu0=1.25663706127(20)×10−6 N⋅A−2

// divide by number of primitive cells in supercelland Vol of prim unitcell
// thus we have not Pel in units of |e|A/A^3=|e|/A^2. For SI we need it in C/m^2
// |e|=1.602189e-19 Coulomb
// A=1e-10 m
// i.e. |e|/A^2=1.602189e+1=16.02189 C/m^2
double Pfact=0.01*16.02189/inputpars.cs.pVol()/8.8541878188e-12;  // factor 0.01 to transform from |e|pm to |e|A 
   // epsilon0 = 8.8541878188(14)×10−12 C2⋅kg−1⋅m−3⋅s2

if (ini.displayall==1)   // display spincf if button is pressed
 {   strcpy(outfilename,"./results/.");strcpy(outfilename+11,ini.prefix);
     strcpy(outfilename+11+strlen(ini.prefix),"spins.eps");
     fout = fopen_errchk (outfilename, "w");
     snprintf(text,MAXNOFCHARINLINE,"fecalc:%i spins, iteration %i initial values sta=%g spinchange=%g",sps.n(),r,sta,spinchange);
     sps.eps(fout,text);
     fclose (fout);
      fprintf(stdout,"%s\n",text);
      sps.print(stdout);
     snprintf(text,MAXNOFCHARINLINE,"fecalc:%i meanfields, iteration %i initial values sta=%g spinchange=%g",sps.n(),r,sta,spinchange);
      fprintf(stdout,"%s\n",text);
      mf.print(stdout);
  
     sleep(200);
 }

// mf loop for selfconsistency **********************************************************
// mf loop for selfconsistency **********************************************************
// mf loop for selfconsistency **********************************************************
time_t start, start2;  
//if (ini.verbose==1){fprintf(stderr,"l");fflush(stderr);}
for (r=1;sta>ini.maxstamf;++r)
{if (spinchange>ini.maxspinchange)
    {for(i=0;i<(sdim+2)*(1+exstr);++i)delete []JS[i];
     delete []JS;delete []lnzi;delete []ui;
          for (i=1;i<=sps.na();++i){for(j=1;j<=sps.nb();++j){for(k=1;k<=sps.nc();++k)
     {for (l=1;l<=inputpars.cs.nofatoms;++l){int im1=i-1,jm1=j-1,km1=k-1;
      delete Icalcpars[inputpars.cs.nofatoms*sps.in(im1,jm1,km1)+l-1];
     }}}} delete []Icalcpars;
     if (ini.verbose==1) {fprintf(stderr,"feDIV!MAXspinchangE");}
#ifdef _THREADS
MUTEX_LOCK (&mutex_ini_nofmaxspinchangeDIV);
#endif
     ++ini.nofmaxspinchangeDIV;
#ifdef _THREADS
MUTEX_UNLOCK (&mutex_ini_nofmaxspinchangeDIV);
#endif
     return 2*FEMIN_INI+1;}

 //1. calculate mf from sps (and calculate sta) |||||||||||||||||||||||||||||||||||||||||||
start = time(0);
 sta=0;dE=0; if(ini.doeps)mf.epsmf=0;
 for (i=1;i<=sps.na();++i){for(j=1;j<=sps.nb();++j){for(k=1;k<=sps.nc();++k)
 {  if(ini.doeps)mf.epsmf+=GG*sps.m(i,j,k);
  
  calc_mfijk(mf.mf(i,j,k),sps,i,j,k,exstr,ini,sdim,GG,JS,inputpars,diagonalexchange);

  diff=mf.mf(i,j,k)-mfold.mf(i,j,k);sta+=diff*diff;

 // dE-=0.5*diff*(const Vector&)sps.m(i,j,k); // here we tried to calculate dE - energy difference for the step
  diff*=stepratio;mf.mf(i,j,k)=mfold.mf(i,j,k)+diff;//step gently ... i.e. scale change of MF with stepratio
  
  }}}
  // normalize mf.epsmf to crystallographic primitive unit cell (in accordance with elastic constants!)
  mf.epsmf/=sps.n();
// if(r==1){mf.print_human_readable(stdout);}


  
  sta=sqrt(sta/sps.n()/inputpars.cs.nofatoms);
  bigstep=fmodf(ini.bigstep-0.0001,1.0);
  if (ini.bigstep>1.0){smallstep=bigstep/(ini.bigstep-bigstep);}else{smallstep=bigstep/5;}
  if (r==1) {stepratio=smallstep;dE=0;} //in first loop initialize stepratio to smallstep
  if (staold<sta&&stepratio==bigstep){stepratio=smallstep;slowct=10;}//if sta increases then set stepratio to bigstep
  if (staold>sta&&stepratio<bigstep){--slowct;if (slowct<=0)stepratio=bigstep;} // at least for 10 cycles
  staold=sta;
// dE/=(double)sps.n()*sps.nofatoms; //normalise to formula unit the energy difference for this step
// if (dE>KB*T&&r>10&&stepratio<bigstep)printf("sta=%g dE=%g r=%i stepratio=%g spinschange=%g\n",sta,dE,r,stepratio,spinchange);
// ---> printing this dE  yields the result, that dE is > KB*T always when the strucuture
// is oscillating and finally diverges because of MAXSPINCHANGE reached.
#ifdef _THREADS
MUTEX_LOCK (&mutex_ini_calcmf_duration);
#endif
 ini.calcmf_duration+= (double)(time(0) - start);
// if(ini.calcmf_duration>100000){fprintf("#Error ini.calcmf_duration=%g \n",ini.calcmf_duration);exit(1);}
#ifdef _THREADS
MUTEX_UNLOCK (&mutex_ini_calcmf_duration);
#endif
start2 = time(0);
 if ((ini.maxnofmfloops<=1&&r==1)||(r==2&&ini.maxnofmfloops==2)){sta=0;} // end loop on first calculation of MF from sps if no MF looping required
else
{mfold=mf;
 //if (r==1&&verbose==1){fprintf(stderr,"m");fflush(stderr);}

// - if ini.demag ==1 : calculate magnetisation and polarisation in order to
// be able to correct applied field with demagnetisating / depolarising field
if(ini.demag==1)
{
Vector mom(1,3),d1(1,inputpars.cs.nofcomponents);
Vector M(1,3);M=0;
Vector Pel(1,3);Pel=0;
    for (l=1;l<=inputpars.cs.nofatoms;++l){
    // go through magnetic unit cell and sum up the contribution of every atom
    for(i=1;i<=sps.na();++i){for(j=1;j<=sps.nb();++j){for(k=1;k<=sps.nc();++k){
      for(m1=1;m1<=inputpars.cs.nofcomponents;++m1){d1[m1]=mf.mf(i,j,k)[inputpars.cs.nofcomponents*(l-1)+m1];}                  
     (*inputpars.jjj[l]).mcalc(mom,T, d1,Hint,(*inputpars.jjj[l]).Icalc_parstorage);
     M+=mom;
     if(fabs(inputpars.totalcharge)<SMALLCHARGE)
       if((*inputpars.jjj[l]).pelcalc(mom,T, d1,Hint,(*inputpars.jjj[l]).Icalc_parstorage))
         Pel+=mom; // sum dipolar moments
                  
    }}}}
    M=(Mfact/(double)sps.n())*ini.N*M;
    
    // calculate internal H-field by considering demagnetising field
  for(i=1;i<=3;++i)Hint(i)=Happ(i)-M(i);
  if(fabs(inputpars.totalcharge)<SMALLCHARGE)
  {Pel*=Pfact/(double)sps.n();//calculate internal E-field by considering depolarisation field
      for(i=4;i<=6;++i)Hint(i)=Happ(i)-Pel(i-3);
   }

}


//2. calculate sps from mf||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
 for (i=1;i<=sps.na();++i){for(j=1;j<=sps.nb();++j){for(k=1;k<=sps.nc();++k)
 {diff=sps.m(i,j,k);
  int im1=i-1,jm1=j-1,km1=k-1,s=sps.in(i,j,k),ss=sps.in(im1,jm1,km1);
   calc_spsijk(sps.m(i,j,k),mf,i,j,k,inputpars,T,Hint,lnzi,ui,s,ss,Icalcpars);

  diff-=sps.m(i,j,k);
  spinchange+=sqrt(diff*diff)/sps.n();
  }}}


  if(ini.doeps){// if doeps<0 we do not want to set sps.epsilon but fix it

                 // here should come the exchange striction: calculate correlation function
                // and multiply with  corresponding derivative of two ion interaction
                // --> and add to mf.epsmf
                // corrfunc(Matrix & jj,int & n, int & l,par & inputpars,spincf & sps)
                // jj a nofcomponents x nofcomponents Matrix
                // l ... sublattic (atom) index
                // n ... neighbour number in neighbour list
if(ini.ipx!=NULL||ini.ipeps1!=NULL){int iparanz; 
 
                for(l=1;l<=inputpars.cs.nofatoms;++l)
                {if(ini.ipx!=NULL){iparanz=(*(*ini.ipx).jjj[l]).paranz;}else{iparanz=(*(*ini.ipeps1).jjj[l]).paranz;}
                 for(n=1;n<=iparanz;++n)
                 {//calculate spincorrelation function of neighbour n of sublattice l
                   
                   if(ini.ipx!=NULL)corrfunc(II,n,l,(*ini.ipx),sps);
                   else corrfunc(II,n,l,(*ini.ipeps1),sps);

                   double dldlssumx=0,dldlssumy=0,dldlssumz=0;
                   double dldlssumeps1=0,dldlssumeps2=0,dldlssumeps3=0;
                   double dldlssumeps4=0,dldlssumeps5=0,dldlssumeps6=0;
                        if(ini.ipx!=NULL){
                   for(int dl=1;dl<=inputpars.cs.nofcomponents;++dl)
                    for(int dls=1;dls<=inputpars.cs.nofcomponents;++dls){   
                        dldlssumx+=(*(*ini.ipx).jjj[l]).jij[n](dl,dls)*II(dl,dls);
                        dldlssumy+=(*(*ini.ipy).jjj[l]).jij[n](dl,dls)*II(dl,dls);
                        dldlssumz+=(*(*ini.ipz).jjj[l]).jij[n](dl,dls)*II(dl,dls);}

mf.epsmf(1)+=0.5*(*(*ini.ipx).jjj[l]).dr[n](1)*dldlssumx;  // we can take dr from ipx because ipy ipz have all the same dr !
mf.epsmf(2)+=0.5*(*(*ini.ipy).jjj[l]).dr[n](2)*dldlssumy;
mf.epsmf(3)+=0.5*(*(*ini.ipz).jjj[l]).dr[n](3)*dldlssumz;
//if((*(*ini.ipx).jjj[l]).dn[n](3)==0){III=II(1,3,1,3);dn=(*(*ini.ipx).jjj[l]).dn[n];sl=(*inputpars.jjj[l]).sublattice[n];}
mf.epsmf(4)+=0.25*(*(*ini.ipz).jjj[l]).dr[n](2)*dldlssumz;
mf.epsmf(4)+=0.25*(*(*ini.ipy).jjj[l]).dr[n](3)*dldlssumy;
mf.epsmf(5)+=0.25*(*(*ini.ipz).jjj[l]).dr[n](1)*dldlssumz;
mf.epsmf(5)+=0.25*(*(*ini.ipx).jjj[l]).dr[n](3)*dldlssumx;
mf.epsmf(6)+=0.25*(*(*ini.ipy).jjj[l]).dr[n](1)*dldlssumy;
mf.epsmf(6)+=0.25*(*(*ini.ipx).jjj[l]).dr[n](2)*dldlssumx;   

                                           }

                       if(ini.ipeps1!=NULL){
                    for(int dl=1;dl<=inputpars.cs.nofcomponents;++dl)
                    for(int dls=1;dls<=inputpars.cs.nofcomponents;++dls){   
                         dldlssumeps1+=(*(*ini.ipeps1).jjj[l]).jij[n](dl,dls)*II(dl,dls);

                        if(ini.ipeps2!=NULL){dldlssumeps2+=(*(*ini.ipeps2).jjj[l]).jij[n](dl,dls)*II(dl,dls);}
                        if(ini.ipeps3!=NULL){dldlssumeps3+=(*(*ini.ipeps3).jjj[l]).jij[n](dl,dls)*II(dl,dls);}
                        if(ini.ipeps4!=NULL){dldlssumeps4+=(*(*ini.ipeps4).jjj[l]).jij[n](dl,dls)*II(dl,dls);}
                        if(ini.ipeps5!=NULL){dldlssumeps5+=(*(*ini.ipeps5).jjj[l]).jij[n](dl,dls)*II(dl,dls);}
                        if(ini.ipeps6!=NULL){dldlssumeps6+=(*(*ini.ipeps6).jjj[l]).jij[n](dl,dls)*II(dl,dls);}
                                                                        }


mf.epsmf(1)+=0.5*dldlssumeps1; 
mf.epsmf(2)+=0.5*dldlssumeps2; 
mf.epsmf(3)+=0.5*dldlssumeps3; 
mf.epsmf(4)+=0.5*dldlssumeps4; 
mf.epsmf(5)+=0.5*dldlssumeps5; 
mf.epsmf(6)+=0.5*dldlssumeps6;
 

                                           }




                 
               }}}
                 if(ini.doeps>0)sps.epsilon=inputpars.CelInv*(mf.epsmf+sigma);
               }
//if(Norm(Happ)>SMALL&&r==80){myPrintVector(Happ);
//sps.print(stdout);myPrintVector(sps.epsilon,"epsilon");
//exit(0);}

  //treat program interrupts
  #ifdef _THREADS
  MUTEX_LOCK (&mutex_tests);
  #endif
  checkini(ini);
  #ifdef _THREADS
  MUTEX_UNLOCK (&mutex_tests);
  #endif
if (ini.displayall==1)  // if all should be displayed - write sps picture to file .spins.eps
 {
     strcpy(outfilename,"./results/.");strcpy(outfilename+11,ini.prefix);
     strcpy(outfilename+11+strlen(ini.prefix),"spins.eps");
     fout = fopen_errchk (outfilename, "w");
     snprintf(text,MAXNOFCHARINLINE,"fecalc:%i spins, MF iteration %i sta=%g ini.maxstamf=%g spinchange=%g",sps.n(),r,sta,ini.maxstamf,spinchange);
     sps.eps(fout,text);
     fclose (fout);

      fprintf(stdout,"%s\n",text);
      sps.print(stdout);
   snprintf(text,MAXNOFCHARINLINE,"... as calculated from %i meanfields, MF iteration %i sta=%g spinchange=%g",sps.n(),r,sta,spinchange);
      fprintf(stdout,"%s\n",text);
      mf.print(stdout);
  
     sleep(200);
 }
   //for verbose mode do some outputs
 if (ini.verbose==1)
 {if (time(0)-time_of_last_output>2)
  {time_of_last_output=time(0);
   strcpy(outfilename,"./results/.");strcpy(outfilename+11,ini.prefix);
     strcpy(outfilename+11+strlen(ini.prefix),"fe_status.dat");
     fout = fopen_errchk (outfilename, "a");
     fe=evalfe(U,Eelastic,sigma,sps,mf,ini,inputpars, T,lnzi,ui);

  #ifndef _THREADS
   fprintf(fout,"%i %g %g %g %g %g %g\n",(int)time(0),log((double)r)/log(10.0),log(sta)/log(10.0),log(spinchange+1e-10)/log(10),stepratio,100*(double)ini.successrate/ini.nofcalls,fe);
   #else
   htcalc_input *tin; int thrid;
   if ((tin=(htcalc_input*)THRLC_GET(threadSpecificKey))==THRLC_GET_FAIL) thrid = 0; else thrid = tin->thread_id+1;
   fprintf(fout,"%i %g %g %g %g %g %g %i\n",(int)time(0),log((double)r)/log(10.0),log(sta)/log(10.0),log(spinchange+1e-10)/log(10),stepratio,100*(double)ini.successrate/ini.nofcalls,fe,thrid);
   #endif
   fclose(fout);
  }
 }
if (r>ini.maxnofmfloops){if(ini.nofMCsteps==0) 
    {     if (ini.verbose==1) {fprintf(stderr,"feDIV!MAXlooP");fflush(stderr);}
     for(i=0;i<(sdim+2)*(1+exstr);++i)delete []JS[i];
     delete []JS;delete []lnzi;delete []ui;
     for (i=1;i<=sps.na();++i){for(j=1;j<=sps.nb();++j){for(k=1;k<=sps.nc();++k)
     {for (l=1;l<=inputpars.cs.nofatoms;++l){int im1=i-1,jm1=j-1,km1=k-1;
      delete Icalcpars[inputpars.cs.nofatoms*sps.in(im1,jm1,km1)+l-1];
     }}}} delete []Icalcpars;

#ifdef _THREADS
MUTEX_LOCK (&mutex_ini_nofmaxloopDIV);
#endif
     ++ini.nofmaxloopDIV;
#ifdef _THREADS
MUTEX_UNLOCK (&mutex_ini_nofmaxloopDIV);
#endif
     return 2*FEMIN_INI;}
                         else{sta=0;}} // continue with Monte Carlo
}
#ifdef _THREADS
MUTEX_LOCK (&mutex_ini_calcsps_duration);
#endif
   ini.calcsps_duration += (double)(time(0) - start2);
// if(ini.calcsps_duration>100000){fprintf("#Error ini.calcsps_duration=%g \n",ini.calcsps_duration);exit(1);}
#ifdef _THREADS
MUTEX_UNLOCK (&mutex_ini_calcsps_duration);
#endif   
}
// cout << "Time taken by calculate mf from sps : " << fixed   << av << setprecision(5); cout << " sec " << endl;
// cout << "Time taken by calculate sp from mf : " << fixed   << av2 << setprecision(5); cout << " sec " << endl;

// end mf loop for selfconsistency **********************************************************
// end mf loop for selfconsistency **********************************************************
// end mf loop for selfconsistency **********************************************************
//printf ("hello end of selfconsistency loop after %i MF iterations\n",r);
//for(int ec=1;ec<=6;++ec)printf("mf.eps(%i)=%g ",ec,mf.epsmf(ec));printf("\nsl=%i\n",sl);
//myPrintMatrix(stdout,III);
// myPrintVector(stdout,dn);



// initialize ui[s][l] for maxnofmfloops==1  (without changing sps)
if(ini.maxnofmfloops==1)for (i=1;i<=sps.na();++i)for(j=1;j<=sps.nb();++j)for(k=1;k<=sps.nc();++k)
  {int im1=i-1,jm1=j-1,km1=k-1,s=sps.in(i,j,k),ss=sps.in(im1,jm1,km1);
  calc_spsijk(diff,mf,i,j,k,inputpars,T,Hint,lnzi,ui,s,ss,Icalcpars);}


// ***************************************************************************
// do real Monte Carlo simulation - only for positive ini.nofMCsteps !!!
// ***************************************************************************
if(ini.nofMCsteps>0)
{ if(ini.demag!=0){fprintf(stderr,"Error mcphasit: for Monte Carlo simulations the demagnetisation correction in the Monte Carlo loop can currently not be applied - exiting\n"); exit(EXIT_FAILURE);}
// Real Monte Carlo Remarks
// - one has to take energy eigenstates and not arbitrary states of the subsystems(ions),
//   if one takes arbitrary randum quantum states, then a schottky crystal field 
//   peak in specific heat cannot be desribed, because energies are continously and not
//   discrete
// - free energy calculation is not trivial, the metropolis random walk delivers
//   not the boltzmann probabilities, only physical observables
// - careful choose the initial ui[l][s] in this loop depending on maxnofmfloops, if
//   we are to calculate physical properties or just try a monte carlo: probably
//   best approach: take spins and mean fields and find the most nearby energy eigenstate
//   for each ion to represent best the spin (coming from a stabilised mf or from a previous
//   monte carlo run)
//  warmup = 10% = 0.1 of the nofMCsteps (without doing observable averages)
#define WARMUP 0.1
// energy histogramm
// number of points in histogram
#define EHIST_NOFPOINTS 400
// width in energy 
#define EHIST_WIDTH      0.1*KB*T
// try to do initial half of the Monte Carlo Loop starting with high Tm and approaching T from above
// #define TSTART   3000+T
// .. no do it with the same T all the time:
#define TSTART   T
int hi[EHIST_NOFPOINTS];int iE;for(iE=0;iE<EHIST_NOFPOINTS;++iE)hi[iE]=0;

double TT=0;
ComplexVector *** states;states= new ComplexVector ** [sdim+2];
for(i=0;i<=sdim+1;++i){states[i]=new ComplexVector * [inputpars.cs.nofatoms+1];
                       for(l=1;l<=inputpars.cs.nofatoms;++l)states[i][l]=NULL;
                      }
for (i=1;i<=sps.na();++i)for(j=1;j<=sps.nb();++j)for(k=1;k<=sps.nc();++k)
 { int im1=i-1,jm1=j-1,km1=k-1;int s=sps.in(i,j,k),ss=sps.in(im1,jm1,km1);
  calc_spsijk(sps.m(i,j,k),mf,i,j,k,inputpars,TT,Hint,lnzi,ui,s,ss,Icalcpars,states[sps.in(i,j,k)]);
  // subtract from ui the exchange energy term, because it refers to old exchange fields
  for(l=1;l<=inputpars.cs.nofatoms;++l){
      int lm1m3=inputpars.cs.nofcomponents*(l-1);
      for(m1=1;m1<=inputpars.cs.nofcomponents;++m1)
       ui[sps.in(i,j,k)][l]+=mf.mf(i,j,k)(lm1m3+m1)*sps.m(i,j,k)(lm1m3+m1);
                                       }
 }

// recalculate all mean fields for the initial spin configuration to obtain correct initial energy E0
for (i=1;i<=sps.na();++i)for(j=1;j<=sps.nb();++j)for(k=1;k<=sps.nc();++k)
  {calc_mfijk(mf.mf(i,j,k),sps,i,j,k,exstr,ini,sdim,GG,JS,inputpars,diagonalexchange);
  // add to ui the new - correct exchange energy term
  for(l=1;l<=inputpars.cs.nofatoms;++l){
      int lm1m3=inputpars.cs.nofcomponents*(l-1);
      for(m1=1;m1<=inputpars.cs.nofcomponents;++m1)
       ui[sps.in(i,j,k)][l]-=mf.mf(i,j,k)(lm1m3+m1)*sps.m(i,j,k)(lm1m3+m1);
                                       }
 }

// now call evalfe to get E0 correctly ..
double E0;
evalfe(E0,Eelastic,sigma,sps,mf,ini,inputpars, TT,lnzi,ui);






// this is a ring storage for histogram: hi[0] stores number of runs for E0( initial
// state energy), larger energies are in hi[1,2,...], smaller energies in hi[99,98,...]


double E=0;  
Vector d1(1,inputpars.cs.nofcomponents);
Vector Imom(1,inputpars.cs.nofcomponents);
Vector mn(1,inputpars.cs.nofatoms*inputpars.cs.nofcomponents);
Vector mo(1,inputpars.cs.nofatoms*inputpars.cs.nofcomponents);
Vector En(1,inputpars.cs.nofatoms);
U=0;


Vector totalJ(1,inputpars.cs.nofcomponents);
Vector dtotalJ(1,inputpars.cs.nofcomponents);
Vector magmom(1,3); 
 Vector dmagmom(1,3),mom(1,3);
Vector tJ(1,inputpars.cs.nofcomponents);
double Tm;
if(physprops!=NULL){(*physprops).totalJ=0; // total operator moment <I>
		    totalJ=sps.totalJ();
		    (*physprops).m=0; // magnetic moment
		    magmom=0;
    for (l=1;l<=inputpars.cs.nofatoms;++l){
    // go through magnetic unit cell and sum up the contribution of every atom
    for(i=1;i<=sps.na();++i){for(j=1;j<=sps.nb();++j){for(k=1;k<=sps.nc();++k){
     int im1=i-1,jm1=j-1,km1=k-1;
      (*inputpars.jjj[l]).mcalc(dmagmom,TT, d1,Hint,(*Icalcpars[inputpars.cs.nofatoms*sps.in(im1,jm1,km1)+l-1]),states[sps.in(i,j,k)][l]);
     magmom+=dmagmom;
    }}}}
    magmom/=(double)sps.n()*(double)sps.nofatoms;
    Tm=T;
                   }
else {Tm=TSTART;}
// remember to introduce into ICalc T=0 beahviour (random state energy and moment!)
int nofMC=(ini.nofMCsteps+2)*sps.n()/2;nofMC*=2;bool keep=false;
// TSTART*ff^(nofMC/2)=T
// ln(TSTART)+ln(ff)*nofMC/2=ln(T)
// ff=exp(2*(ln(T)-ln(TSTART))/nofMC)
//double ff=exp(2*(log(T)-log(TSTART))/nofMC);
//printf("start Monte Carlo random loop -\n"); 
// Monte Carlo random loop ---------------------------------------------------------
for(r=1;r<nofMC;++r) 
{// choose a random spin (i.e. primitive unit cell with nofatoms spins:)
                        int na=sps.na(),nb=sps.nb(),nc=sps.nc();
	                 i=rndint(na);
		         j=rndint(nb);
		         k=rndint(nc);
                         l=rndint(inputpars.cs.nofatoms);
		         
// randomize  atoms in unit cell ijk with ICalc T=0 and calculate single ion energy change
 double expEKT;s=sps.in(i,j,k);dE=0;
 int lm1m3=inputpars.cs.nofcomponents*(l-1);
 
// here we update single ion energy ui[s][l] because it has been (long ago) calculated with very ancient exchange fields
 // mf. This should be updated to account for the spin changes on other sites
 // - subtract from ui the old exchange term:
 for(m1=1;m1<=inputpars.cs.nofcomponents;++m1) ui[s][l]+=mf.mf(i,j,k)(lm1m3+m1)*sps.m(i,j,k)(lm1m3+m1);
 // update mean field for spin l (only)

 calc_mfijk(mf.mf(i,j,k),sps,i,j,k,exstr,ini,sdim,GG,JS,inputpars,diagonalexchange,l);
 // update ui[s][l] with current exchange field
  for(m1=1;m1<=inputpars.cs.nofcomponents;++m1){d1(m1)=mf.mf(i,j,k)(lm1m3+m1);
                                                ui[s][l]-=d1(m1)*sps.m(i,j,k)(lm1m3+m1);}

 if(physprops!=NULL){int im1=i-1,jm1=j-1,km1=k-1;
 (*inputpars.jjj[l]).mcalc(mom,TT, d1,Hint,(*Icalcpars[inputpars.cs.nofatoms*sps.in(im1,jm1,km1)+l-1]),states[s][l]);
 }

 // now create randomly a new moment Imom and En(l) to be taken as new energy ui[s][l]
  mn=sps.m(i,j,k); // initialize mn to set all nofatoms spins
 ComplexVector savs(1, (*states[s][l]).Hi());savs=(*states[s][l]);
 int im1=i-1,jm1=j-1,km1=k-1;
 (*inputpars.jjj[l]).Icalc(Imom,TT,d1,Hint,lnzi[s][l],En(l),(*Icalcpars[inputpars.cs.nofatoms*sps.in(im1,jm1,km1)+l-1]),states[s][l]);
  // returns the moment Imom and the energy En(l) of a random chosen Energy eigenstate, 
  // which is returned in states[s][l] (to be used for physical property calculations)
   if(isnan(En(l))){fprintf (stderr, "MC_loop: Icalc returns ui=nan for s=%i l=%i\n",s,l);exit (EXIT_FAILURE);}
   if(isnan(lnzi[s][l])){fprintf (stderr, "MC_loop:Icalc returns lnzi=nan for s=%i l=%i\n",s,l);exit (EXIT_FAILURE);}
    for(m1=1;m1<=inputpars.cs.nofcomponents;++m1){
      mn(lm1m3+m1)=Imom[m1];
     if(physprops!=NULL){dtotalJ(m1)=(Imom[m1]-sps.m(i,j,k)(lm1m3+m1))/(sps.n()*sps.nofatoms);}
        }
if(physprops!=NULL){ dmagmom=-mom;int im1=i-1,jm1=j-1,km1=k-1;
                        (*inputpars.jjj[l]).mcalc(mom,TT, d1,Hint,(*Icalcpars[inputpars.cs.nofatoms*sps.in(im1,jm1,km1)+l-1]),states[s][l]);
                         dmagmom+=mom;dmagmom*=1.0/(sps.n()*sps.nofatoms);
                        }
   

 // update energy of the ensemble
  // single ion term and  two ion terms ( two ion term is included in ui !!
 // the usual correction term with prefactor 0.5 is not necessary: we count only one spin
 // in the mean field of all others, yet want to calculate the energy change of the
 // whole supercell  )
// But: there is one problem - the "self energy" term in the interaction energy -
//      -0.5*sps.m(ijk)(l)*JS[0](l)*sps.m(ijk)(l) which changes in the new configuration
//      to -0.5*Imom*JS[0](l)*Imom ... the contribution of ion l to this term is
//      not included correctly in dE=En(l)-ui[s][l], because En(l) calculated above 
//      estimates this term as -Imom*mf=-Imom*JS[0](l)*sps.m(ijk)(l), i.e. the
//      En(l) has to be modified to include this term correctly.
//      and  ui[s][l] calculated previously
//      estimates this term as -sps.m(ijk)(l)*mf=-sps.m(ijk)(l)*JS[0](l)*sps.m(ijk)(l), i.e. the
//      ui[s][l] used for dE calculation  has also to be modified to include this term correctly.
double selfenergycorrection_En=0,selfenergycorrection_ui=0;

for(m1=1;m1<=inputpars.cs.nofcomponents;++m1)
  {double d=0,dd=0,ddd,dds; for(int m2=1;m2<=inputpars.cs.nofcomponents;++m2){
               //d+=JS[0][l-1](m1,lm1m3+m2)*(sps.m(i,j,k)(lm1m3+m2)-0.5*Imom(m2));
               //dd+=JS[0][l-1](m1,lm1m3+m2)*(sps.m(i,j,k)(lm1m3+m2)-0.5*sps.m(i,j,k)(lm1m3+m2));
               ddd=JS[0][l-1](m1-1,lm1m3+m2-1)*sps.m(i,j,k)(lm1m3+m2); // I think this cannot be speeded up 
               dds=JS[0][l-1](m1-1,lm1m3+m2-1)*Imom(m2);               // using JS.matrix_vector_product_dense, because lm1m3+m2-1 does not run over the whole range of indices ...
               d+=ddd-0.5*dds;
              // ds+=ddd-dds;
               dd+=0.5*ddd;
                                                                     }
   selfenergycorrection_En+=Imom(m1)*d;
   // Encorr+=Imom(m1)*ds;
   selfenergycorrection_ui+=sps.m(i,j,k)(lm1m3+m1)*dd;

}

    dE=En(l)+selfenergycorrection_En-ui[s][l]-selfenergycorrection_ui;
// En(l)=En(l)+Encorr; // Encorr not necessary, because new ui[s][l] should refer to the old mf !

 // monte carlo stepping according to metropolis 1953 - check if we should do the step (i.e. keep=true)
 keep=true;double xi;
 if(dE>0){if(dE/(KB*Tm)<HUGE_EXP)expEKT=exp(-dE/(KB*Tm)); else  expEKT=0;
         xi=rnd(1);if(xi>expEKT){keep=false;(*states[s][l])=savs;}
         }  

// sweep from high T to low T during warmup
 if(r>nofMC*WARMUP){Tm=T;}
 else {U=0;if(Tm>T){//Tm*=ff;
               Tm-=4*(TSTART-T)/(WARMUP*nofMC);
              }}

if(keep==true)
{
/*
{// ************* 
// alternative way of calculating dE - for check
 // subtract from ui the exchange energy term, because it refers to old exchange fields
for (int i=1;i<=sps.na();++i)for(int j=1;j<=sps.nb();++j)for(int k=1;k<=sps.nc();++k)
 {   for(int l=1;l<=inputpars.cs.nofatoms;++l){
      int lm1m3=inputpars.cs.nofcomponents*(l-1);
      for(m1=1;m1<=inputpars.cs.nofcomponents;++m1)
       ui[sps.in(i,j,k)][l]+=mf.mf(i,j,k)(lm1m3+m1)*sps.m(i,j,k)(lm1m3+m1);
                                       }
 }

 sps.m(i,j,k)=mn;
 
// recalculate all mean fields for the new spin configuration to obtain correct initial energy EE
for (int i=1;i<=sps.na();++i)for(int j=1;j<=sps.nb();++j)for(int k=1;k<=sps.nc();++k)
  {calc_mfijk(mf.mf(i,j,k),sps,i,j,k,exstr,ini,sdim,GG,JS,inputpars,diagonalexchange);
  // add to ui the new - correct exchange energy term
  for(int l=1;l<=inputpars.cs.nofatoms;++l){
      int lm1m3=inputpars.cs.nofcomponents*(l-1);
      for(m1=1;m1<=inputpars.cs.nofcomponents;++m1)
       ui[sps.in(i,j,k)][l]-=mf.mf(i,j,k)(lm1m3+m1)*sps.m(i,j,k)(lm1m3+m1);
                                       }
 }
 ui[s][l]=En(l);

double EE;evalfe(EE,Eelastic,sigma,sps,mf,ini,inputpars, TT,lnzi,ui);
double dEE=(EE-E0)*sps.n()*sps.nofatoms-E;
if(fabs(dEE-dE)>0.01){printf("r=%i dE=%g dEE=%g\n",r,dE,dEE);exit(0);}
    
// *************
}*/
ui[s][l]=En(l);sps.m(i,j,k)=mn;
E+=dE;
if(physprops!=NULL){totalJ+=dtotalJ;
                    magmom+=dmagmom;
                   }
//if(E<(-0.4-E0)*sps.n()*sps.nofatoms){printf("r=%i E=%g \n",r,E/(sps.n()*sps.nofatoms)+E0);exit(0);}

}


// update energy histogram
// determine point iE
if(physprops!=NULL)if(r>nofMC*WARMUP)
{iE=(int)rint(E/(EHIST_WIDTH*sps.n()*sps.nofatoms));
while(iE<0)iE+=EHIST_NOFPOINTS;
while(iE>EHIST_NOFPOINTS-1)iE-=EHIST_NOFPOINTS;
    ++hi[iE];
}
 // here make averages of observables
 // energy
 if(r>nofMC*WARMUP)U+=E;//printf("%i %g %g %g\n",r,E,xi,En(1));
if(physprops!=NULL)if(r>nofMC*WARMUP){
 // <I>
                   (*physprops).totalJ+=totalJ;
// <M> magnetic moment
                    (*physprops).m+=magmom;
     }

//treat program interrupts
  #ifdef _THREADS
  MUTEX_LOCK (&mutex_tests);
  #endif
  checkini(ini);
  #ifdef _THREADS
  MUTEX_UNLOCK (&mutex_tests);
  #endif

if (ini.verbose)
 {if (time(0)-time_of_last_output>2)
  {time_of_last_output=time(0);
   strcpy(outfilename,"./results/.");strcpy(outfilename+11,ini.prefix);
     strcpy(outfilename+11+strlen(ini.prefix),"fe_status.dat");
     fout = fopen_errchk (outfilename, "a");
     
  #ifndef _THREADS
   fprintf(fout,"%i %g %g %g\n",(int)time(0),log((double)r)/log(10.0),E/(sps.n()*sps.nofatoms)+E0,U/(r*sps.n()*sps.nofatoms)+E0);
   #else
   htcalc_input *tin; int thrid;
   if ((tin=(htcalc_input*)THRLC_GET(threadSpecificKey))==THRLC_GET_FAIL) thrid = 0; else thrid = tin->thread_id+1;
   fprintf(fout,"%i %g %g %g %i\n",(int)time(0),log((double)r)/log(10.0),E/(sps.n()*sps.nofatoms)+E0,U/(r*sps.n()*sps.nofatoms)+E0,thrid);
   #endif
   fclose(fout);
  }
 if (ini.displayall==1){strcpy(outfilename,"./results/.");strcpy(outfilename+11,ini.prefix);
     strcpy(outfilename+11+strlen(ini.prefix),"spins.eps");
      fout = fopen_errchk (outfilename, "w");
        snprintf(text,MAXNOFCHARINLINE,"fecalc:%i spins, MC iteration %i T=%g E(per ion)=%g dE=%g keep=%i changed spin at %i %i %i atomnr %i",sps.n(),r,Tm,E/(sps.n()*sps.nofatoms)+E0,dE,keep,i,j,k,l);
      sps.eps(fout,text);
      fclose (fout);
      fprintf(stdout,"%s\n new spin is:",text);
      myPrintVector(stdout,mn);
      sps.print(stdout);
       snprintf(text,MAXNOFCHARINLINE,"fecalc: meanfields");
      fprintf(stdout,"%s\n",text);
      mf.print(stdout);sleep(2000);}
 }

 } // next Monte Carlo r ---------------------------------------------------------
 // now determine absolute Energy


 
// Energy
 if(nofMC>0)U/=nofMC*(1-WARMUP);   
  U/=sps.n()*sps.nofatoms; U+=E0;

// Operators <I>
 if(physprops!=NULL)if(nofMC>0){
 (*physprops).totalJ=(*physprops).totalJ*(1.0/((1-WARMUP)*nofMC));
 (*physprops).m=(*physprops).m*(1.0/((1-WARMUP)*nofMC));
                    }

 // Z and fe ... DIFFICULT - I do not know how to calculate !!!??????? 
// see histogram method in Bi paper 2015
if(physprops!=NULL){
strcpy(outfilename,"./results/.");strcpy(outfilename+11,ini.prefix);
     strcpy(outfilename+11+strlen(ini.prefix),"mcphas_mc.hst");
fout = fopen_errchk (outfilename, "w");fprintf(fout,"#displaytitle=Monte Carlo Energy Histogram\n" "#Energy  p(E)\n");
    for(iE=0;iE<EHIST_NOFPOINTS;++iE)
{if(iE<EHIST_NOFPOINTS/2)E=E0+iE*EHIST_WIDTH;
 else     E=E0+(iE-EHIST_NOFPOINTS)*EHIST_WIDTH;
fprintf(fout ,"%g %g\n",E,(double)2.0*hi[iE]/nofMC);
//Z=gE*exp(-E/(KB*T))*0.5*nofMC/hi[iE];  // does not work because I do not know degeneracy gE
}
fclose (fout);
}
// if(ini.verbose)printf(" log Z=%g ",log(Z));
// for the moment just take U
fe=U;

//printf("stopping MC run with U=%g meV /ion fe = %g meV /ion",U,fe);
for(i=0;i<=sdim+1;++i){for(l=1;l<=inputpars.cs.nofatoms;++l)if(states[i][l]!=NULL) delete states[i][l];
                       delete [] states[i];
                      }
delete [] states;
}
// ***************************************************************************
// END Monte Carlo simulation 
// ***************************************************************************
else
{// calculate free energy 
// if user wishes, store individual contributions in physprop
if(ini.save_meV_files==1)
{ fe=evalfe(U,Eelastic,sigma,sps,mf,ini,inputpars, T,lnzi,ui,physprops);
  if(physprops!=NULL){(*physprops).Gs=0;
                      (*physprops).Gsa*=0;
                      (*physprops).G=0;
/*Vector Gs;  // vector 1-nofatoms: magnetoelastic or mixing energies of displacement and strain
               // i.e. G(s)=sum_{a=1}^{nofcomponents}  Gsa(a)
Matrix Gsa; // individual contribution to Gs: i.e. Gsa=-sum_{d=1,...,6}eps_d G^{da}<I^s_a>               
double G; // magnetoelastic(magnetic electorns)+Gmixing(phonons) energy= sum_s G(s)
*/

       Vector eG(1,inputpars.cs.nofcomponents*inputpars.cs.nofatoms);eG=sps.epsilon*GG;
                      
for(l=1;l<=inputpars.cs.nofatoms;++l)
 {for(int alp=1;alp<=inputpars.cs.nofcomponents;++alp)
  {for (i=1;i<=sps.na();++i)for(j=1;j<=sps.nb();++j)for(k=1;k<=sps.nc();++k)
   {(*physprops).Gsa(l,alp)-=eG((l-1)*inputpars.cs.nofcomponents+alp)*sps.m(i,j,k)((l-1)*inputpars.cs.nofcomponents+alp);
   } 
    (*physprops).Gsa(l,alp)/=(double)sps.n();
    (*physprops).Gs(l)+=(*physprops).Gsa(l,alp);            
   }   
  (*physprops).G+=(*physprops).Gs(l)/inputpars.cs.nofatoms;               
 }
 }
} else
{fe=evalfe(U,Eelastic,sigma,sps,mf,ini,inputpars, T,lnzi,ui);
}
}
if(physprops!=NULL)(*physprops).Hint=Hint; // if physprops are given set (in case of dmag=1 refined)
                                           // internal field Hint

if (ini.displayall==1)
 {
     strcpy(outfilename,"./results/.");strcpy(outfilename+11,ini.prefix);
     strcpy(outfilename+11+strlen(ini.prefix),"spins.eps");
      fout = fopen_errchk (outfilename, "w");
        snprintf(text,MAXNOFCHARINLINE,"fecalc:%i spins, iteration %i sta=%g spinchange=%g fe=%g",sps.n(),r,sta,spinchange,fe);
      sps.eps(fout,text);
      fclose (fout);
      fprintf(stdout,"%s\n",text);
      sps.print(stdout);
       snprintf(text,MAXNOFCHARINLINE,"fecalc:%i meanfields, iteration %i sta=%g spinchange=%g fe=%g",sps.n(),r,sta,spinchange,fe);
      fprintf(stdout,"%s\n",text);
      mf.print(stdout);
      sleep(2000);
  }     

 for(i=0;i<(sdim+2)*(1+exstr);++i)delete []JS[i];
 delete []JS;
  delete []lnzi;delete []ui;
     for (i=1;i<=sps.na();++i){for(j=1;j<=sps.nb();++j){for(k=1;k<=sps.nc();++k)
     {for (l=1;l<=inputpars.cs.nofatoms;++l){int im1=i-1,jm1=j-1,km1=k-1;
 delete Icalcpars[inputpars.cs.nofatoms*sps.in(im1,jm1,km1)+l-1];
     }}}} delete []Icalcpars;
#ifdef _THREADS
MUTEX_LOCK (&mutex_ini_successrate);
#endif
++ini.successrate;
#ifdef _THREADS
MUTEX_UNLOCK (&mutex_ini_successrate);
#endif
return fe;
}

