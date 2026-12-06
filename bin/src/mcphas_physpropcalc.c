

/************************************************************************/
void physpropclc(Vector & H,double T,spincf & sps,mfcf & mf,physproperties & physprops,inipar & ini,par & inputpars)
{ int i,j,k,l,n,m1; char text[MAXNOFCHARINLINE];char outfilename[MAXNOFCHARINLINE];FILE * fin_coq; 
 //save fe and u
//save spinarrangement --------------------------------------------------------------
      physprops.sps=sps;

//save mfarrangement --------------------------------------------------------------
      physprops.mf=mf;

// average over supercell of moments <Is> --------------------------------------------------------------
       physprops.totalJ=sps.totalJ();


 if(ini.maxnofmfloops>0){ // only do something if in MF-mode

 // calculate nettomoment  and topological information from spinstructure -----------------
    Vector mom(1,3),d1(1,inputpars.cs.nofcomponents);physprops.m=0;
    spincf spinconf(mf.na(),mf.nb(),mf.nc(),mf.nofatoms,3);
    for (l=1;l<=inputpars.cs.nofatoms;++l){
    // go through magnetic unit cell and sum up the contribution of every atom
    for(i=1;i<=sps.na();++i){for(j=1;j<=sps.nb();++j){for(k=1;k<=sps.nc();++k){
      for(m1=1;m1<=inputpars.cs.nofcomponents;++m1){d1[m1]=mf.mf(i,j,k)[inputpars.cs.nofcomponents*(l-1)+m1];}                  
     (*inputpars.jjj[l]).mcalc(mom,T, d1,H,(*inputpars.jjj[l]).Icalc_parstorage);
     physprops.m+=mom;for(int nt=1;nt<=3;++nt)spinconf.m(i,j,k)(nt+3*(l-1))=mom(nt);
    }}}}
    physprops.m/=(double)sps.n()*(double)sps.nofatoms;
    physprops.squareUp= spinconf.squareUp();
    physprops.CollaxisAndIndex = spinconf.normalizedCollinearityIndex();
    physprops.ChiralityMagnitude=spinconf.spinChiralityMagnitude();


// electrical polarisation P (makes only sense if total charge is zero)--------------------
// in units C/m^2...
// to get it in|e|/A^2 ... sum dipole moment |e|A of magnetic unit cell and divide by unit cell volume in A^3
if(fabs(inputpars.totalcharge)<SMALLCHARGE)
{ physprops.Pel=0;
for (l=1;l<=inputpars.cs.nofatoms;++l){
    // go through magnetic unit cell and sum up the contribution of every atom
    for(i=1;i<=sps.na();++i){for(j=1;j<=sps.nb();++j){for(k=1;k<=sps.nc();++k){
      for(m1=1;m1<=inputpars.cs.nofcomponents;++m1){d1[m1]=mf.mf(i,j,k)[inputpars.cs.nofcomponents*(l-1)+m1];}                  
     (*inputpars.jjj[l]).pelcalc(mom,T, d1,H,(*inputpars.jjj[l]).Icalc_parstorage);


     physprops.Pel+=mom*0.01; // sum dipolar moments
                    // factor 0.01 to transform from |e|pm to |e|A 
//printf("%s charge=%g pos= ",(*inputpars.jjj[l]).sipffilename,(*inputpars.jjj[l]).charge);myPrintVector(stdout,rijk);
//P=sumi xi ci = sum (X+xi) ci if sumi ci=0
// =sumgs (Xg+xs) cs= sumg  sums (xs cs) 


    }}}}

    physprops.Pel/=(double)sps.n()*inputpars.cs.pVol(); // divide by number of primitive cells in supercelland Vol of prim unitcell
// thus we have not Pel in units of |e|A/A^3=|e|/A^2. For SI we need it in C/m^2
// |e|=1.602189e-19 Coulomb
// A=1e-10 m
// i.e. |e|/A^2=1.602189e+1=16.02189 C/m^2
physprops.Pel*=16.02189;
  if(ini.verbose==1){printf(".. calculating electrical Polarisation\n");}
}else
{physprops.Pel=0;if(ini.verbose==1){printf("...unit cell total charge=%g calculating electrical Polarisation does not make sense\n",inputpars.totalcharge);}}


// thermal expansion - magnetostricton correlation-functions--------------------------------
// according to each neighbour given in mcphas.j a correlation
// function is calculated - up to ini.nofspincorrs neighbours
 int nmax,i1,j1,k1,l1,is;Vector xyz(1,3),d(1,3),d_rint(1,3);
 nmax=ini.nofspincorrs;
for (l=1;l<=inputpars.cs.nofatoms;++l){if(nmax>(*inputpars.jjj[l]).paranz){nmax=(*inputpars.jjj[l]).paranz;}}
 for(n=1;n<=nmax;++n){physprops.jj[n]=0;for(l=1;l<=inputpars.cs.nofatoms;++l){
Matrix jj(1,inputpars.cs.nofcomponents,1,inputpars.cs.nofcomponents);
//calculate spincorrelation function of neighbour n of sublattice l
    corrfunc(jj,n,l,inputpars,sps);
  
for(i1=1;i1<=inputpars.cs.nofcomponents;++i1)
               {physprops.jj[n](i1+inputpars.cs.nofcomponents*inputpars.cs.nofcomponents*(l-1))=jj(i1,i1);
               }
              k1=inputpars.cs.nofcomponents;
           for(i1=1;i1<=inputpars.cs.nofcomponents-1;++i1)
              {for(j1=i1+1;j1<=inputpars.cs.nofcomponents;++j1)
                        {++k1;
physprops.jj[n](k1+inputpars.cs.nofcomponents*inputpars.cs.nofcomponents*(l-1))=jj(i1,j1); //<JaJb>
			++k1;
physprops.jj[n](k1+inputpars.cs.nofcomponents*inputpars.cs.nofcomponents*(l-1))=jj(j1,i1); //<JbJa>
			}
	      }


 }
}

// neutron intensities (structure factor)-----------------------------------------------
      // check if maxnofhklis was modified by user
  if (ini.maxnofhkls!=physprops.maxnofhkls){physprops.update_maxnofhkls(ini.maxnofhkls);}
  int qh,qk,ql;j=0;
  ComplexVector a(1,3),aFT(1,3),qeuklid(1,3);
    complex<double> piq(0,2*3.1415926535),g,gFT;
  ComplexVector * mq;
  Vector ri(1,3);
        double QQ;int na=mf.na(),nb=mf.nb(),nc=mf.nc();
  mq = new ComplexVector [mf.in(na,nb,nc)+2];
  for(i=0;i<=mf.in(na,nb,nc)+1;++i)
  {mq[i]=ComplexVector(1,3*mf.nofatoms);}
  float in;

  //sps.FT(mq); //Fourier trafo of momentum configuration
  for(qh=0;qh<mf.na();++qh){for(qk=0;qk<mf.nb();++qk){for(ql=0;ql<mf.nc();++ql)
     {mq[mf.in(qh,qk,ql)]=0;
     for(i=0;i<mf.na();++i){for(j=0;j<mf.nb();++j){for(k=0;k<mf.nc();++k)
      { g=exp(piq*((double)qh*i/mf.na()+(double)qk*j/mf.nb()+(double)ql*k/mf.nc()));
	for (l=1;l<=mf.nofatoms;++l) {int ip1=i+1,jp1=j+1,kp1=k+1;
                                    for(m1=1;m1<=inputpars.cs.nofcomponents;++m1){d1[m1]=mf.mf(ip1,jp1,kp1)[inputpars.cs.nofcomponents*(l-1)+m1];}                  
                                    (*inputpars.jjj[l]).mcalc(mom,T, d1,H,(*inputpars.jjj[l]).Icalc_parstorage);
                                    mq[mf.in(qh,qk,ql)](3*(l-1)+1)+=g*mom(1);
                                    mq[mf.in(qh,qk,ql)](3*(l-1)+2)+=g*mom(2);
                                    mq[mf.in(qh,qk,ql)](3*(l-1)+3)+=g*mom(3);
                                   }
      }}}
//      fprintf(stdout,"%g %g %g %g %g \n",qh,qk,ql,imag(mq[in(qh,qk,ql)](1)),real(mq[in(qh,qk,ql)](1)));
     }}}
//printf(".. calculating (hkl)\n");
  int n0=0;
 for (qk=1;qk<=mf.nb();++qk)
 {for (ql=1;ql<=mf.nc();++ql) mq[mf.in(na,qk,ql)]=mq[mf.in(n0,qk,ql)];}
 for (qh=1;qh<=mf.na();++qh)
 {for (ql=1;ql<=mf.nc();++ql) mq[mf.in(qh,nb,ql)]=mq[mf.in(qh,n0,ql)];}
 for (qh=1;qh<=mf.na();++qh)
 {for (qk=1;qk<=mf.nb();++qk) mq[mf.in(qh,qk,nc)]=mq[mf.in(qh,qk,n0)];}
 mq[mf.in(na,nb,nc)]=mq[mf.in(n0,n0,n0)];

     // mq[n]=mq[0];

 // inserted 10.5.10 to make comaptible with nonortholattices
     Matrix abc_in_ijk(1,3,1,3),p(1,3,1,3),pstar(1,3,1,3);
     get_abc_in_ijk(abc_in_ijk,inputpars.cs.abc);
     p=abc_in_ijk*inputpars.cs.r; // p is the primitive crystal unit cell in ijk coordinates
     pstar=2*PI*p.Inverse().Transpose();
     Vector nnmin(1,3),nnmax(1,3);
     nlimits_calc(nnmin, nnmax, ini.maxQ, pstar);
     // problem: we want to find all lattice vectors Rn=ni*ai which are within a
     // sphere of radius r from the origin (ai = column vectors of matrix a)
     // this routine returns the maximum and minimum values of ni i=1,2,3
     // by probing the corners of a cube
  if(Norm(nnmax-nnmin)>10000){fprintf(stderr,"Warning mcphasit: calculation of hkl for %g values - might take long: a smaller maxQ in mcphas.ini or a smaller lattice constant in mcphas.j would help ....\n",Norm(nnmax-nnmin)); }  

 j=0;for(qh=0;qh<mf.na();++qh){for(qk=0;qk<mf.nb();++qk){for(ql=0;ql<mf.nc();++ql)
   {
      Vector q(1,3),hkl(1,3),Q(1,3);
      // this is q- Vector
      q(1)=(double)qh/mf.na();q(2)=(double)qk/mf.nb();q(3)=(double)ql/mf.nc();

      // try different Q vectors corresponding to q !!
     int i1,j1,k1;
              for (i1=(int)nnmin(1);i1<=nnmax(1);++i1){//for(i2=-1;i2<=1&&i2-i1!=1;i2+=2){
              for (j1=(int)nnmin(2);j1<=nnmax(2);++j1){//for(j2=-1;j2<=1&&j2-j1!=1;j2+=2){
              for (k1=(int)nnmin(3);k1<=nnmax(3);++k1){//for(k2=-1;k2<=1&&k2-k1!=1;k2+=2){

       Q(1)=q(1)+i1;Q(2)=q(2)+j1;Q(3)=q(3)+k1;
        //project back to big lattice
       hkl=inputpars.rez.Transpose()*Q;

      // qeuklid is Q in ijk coordinate system !
      hkl2ijk(ri,hkl,inputpars.cs.abc);qeuklid(1)=ri(1);qeuklid(2)=ri(2);qeuklid(3)=ri(3);
      QQ=Norm(qeuklid);

     a=0;aFT=0;
     for(l=1;l<=inputpars.cs.nofatoms;++l)
      {//multiply mq by lattice positions exp(iqr_i) and sum into a
       ri=inputpars.rez*(const Vector&)(*inputpars.jjj[l]).xyz; // ri ... atom position with respect to primitive lattice
       gFT=exp(piq*(Q*ri));
       g=gFT*(*inputpars.jjj[l]).debyewallerfactor(QQ)*(*inputpars.jjj[l]).F(QQ); // and formfactor + debey waller factor
        for(l1=1;l1<=3;++l1){
         a(l1)+=g*mq[mf.in(qh,qk,ql)](3*(l-1)+l1);
         aFT(l1)+=gFT*mq[mf.in(qh,qk,ql)](3*(l-1)+l1);
                            }
      }
      if (QQ<ini.maxQ||(i1==0&&j1==0&&k1==0&&ini.maxQ==0))
          {
	   //calculate intensity using polarization factor (a^*.a-|a.q/|q||^2)

	   if (Q==0.0) // tests showed that a*a is square of norm(a) !!! (therefore no conjugate !!!) changed 12.4.03 !!
	    {in=abs((complex<double>)(a*a));}
           else
	    {in=abs((complex<double>)(a*a)-(a.Conjugate()*qeuklid)*(a*qeuklid)/(qeuklid*qeuklid));}

           in/=sps.n()*sps.n()*sps.nofatoms*sps.nofatoms;
           //fprintf(stdout,"%i %i %i %g %g %g\n",qh,qk,ql,in,real(a(1)),imag(a(1)));
           //not implemented: lorentzfactor

           if (in>0.0001&&ini.maxnofhkls>0)
	    {if(j<ini.maxnofhkls)
        	{++j; physprops.hkli[j](1)=hkl(1);
	         physprops.hkli[j](2)=hkl(2);
                 physprops.hkli[j](3)=hkl(3);
	         physprops.hkli[j](4)=in;
		 physprops.hkli[j](5)=real(aFT(1))/(double)sps.n()/(double)sps.nofatoms;
		 physprops.hkli[j](7)=real(aFT(2))/(double)sps.n()/(double)sps.nofatoms;
		 physprops.hkli[j](9)=real(aFT(3))/(double)sps.n()/(double)sps.nofatoms;
		 physprops.hkli[j](6)=imag(aFT(1))/(double)sps.n()/(double)sps.nofatoms;
		 physprops.hkli[j](8)=imag(aFT(2))/(double)sps.n()/(double)sps.nofatoms;
		 physprops.hkli[j](10)=imag(aFT(3))/(double)sps.n()/(double)sps.nofatoms;
		 }
	    else
	        {int jmin,jj; //determine minimal intensity in list
		 jmin=1;for(jj=1;jj<=j;++jj){if(physprops.hkli[jj](4)<physprops.hkli[jmin](4)){jmin=jj;}}
		 if (in>physprops.hkli[jmin](4)) //if calc int is bigger than smallest value in list
		    { physprops.hkli[jmin](1)=hkl(1);
	              physprops.hkli[jmin](2)=hkl(2);
                      physprops.hkli[jmin](3)=hkl(3);
	              physprops.hkli[jmin](4)=in;
	              physprops.hkli[jmin](5)=real(aFT(1))/(double)sps.n()/(double)sps.nofatoms;
		      physprops.hkli[jmin](7)=real(aFT(2))/(double)sps.n()/(double)sps.nofatoms;
		      physprops.hkli[jmin](9)=real(aFT(3))/(double)sps.n()/(double)sps.nofatoms;
		      physprops.hkli[jmin](6)=imag(aFT(1))/(double)sps.n()/(double)sps.nofatoms;
		      physprops.hkli[jmin](8)=imag(aFT(2))/(double)sps.n()/(double)sps.nofatoms;
		      physprops.hkli[jmin](10)=imag(aFT(3))/(double)sps.n()/(double)sps.nofatoms;
		   }
            }
           }}
      }}}//}}}

   }}}physprops.nofhkls=j;
if(ini.verbose==1){printf(".. calculating (hkl) finished\n");}

   spincf * magmom;
    magmom=new spincf(sps.na(),sps.nb(),sps.nc(),inputpars.cs.nofatoms,3);
                   for (l1=1;l1<=inputpars.cs.nofatoms;++l1){
                    // go through magnetic unit cell and sum up the contribution of every atom
                  for(i1=1;i1<=sps.na();++i1){for(j1=1;j1<=sps.nb();++j1){for(k1=1;k1<=sps.nc();++k1){
                   for(m1=1;m1<=inputpars.cs.nofcomponents;++m1){d1[m1]=mf.mf(i1,j1,k1)[inputpars.cs.nofcomponents*(l1-1)+m1];}                  
                   (*inputpars.jjj[l1]).mcalc(mom,T,d1,H,(*inputpars.jjj[l1]).Icalc_parstorage);
                    for(m1=1;m1<=3;++m1){(*magmom).m(i1,j1,k1)(3*(l1-1)+m1)=mom(m1);}
                    }}}}
// display spinstructure
  float * x;x=new float[inputpars.cs.nofatoms+1];float *y;y=new float[inputpars.cs.nofatoms+1];float*z;z=new float[inputpars.cs.nofatoms+1];
		 for (is=1;is<=inputpars.cs.nofatoms;++is)
		   {x[is]=(*inputpars.jjj[is]).xyz[1];
 		    y[is]=(*inputpars.jjj[is]).xyz[2];
		    z[is]=(*inputpars.jjj[is]).xyz[3];}
    snprintf(text,MAXNOFCHARINLINE,"physpropclc:T=%gK, |H|=%gT, Hi=%gT, Hj=%gT, Hk=%gT  %i spins",myround(T),myround(Norm(H)),myround(H(1)),myround(H(2)),myround(H(3)),sps.n());
                    strcpy(outfilename,"./results/.");strcpy(outfilename+11,ini.prefix);
                    strcpy(outfilename+11+strlen(ini.prefix),"spins3dab.eps");
                    fin_coq = fopen_errchk (outfilename, "w");
                     sps.eps3d(fin_coq,text,inputpars.cs.abc,inputpars.cs.r,x,y,z,4,(*magmom));
                    fclose (fin_coq);
                    strcpy(outfilename+11+strlen(ini.prefix),"spins3dac.eps");
                    fin_coq = fopen_errchk (outfilename, "w");
                     sps.eps3d(fin_coq,text,inputpars.cs.abc,inputpars.cs.r,x,y,z,5,(*magmom));
                    fclose (fin_coq);
                    strcpy(outfilename+11+strlen(ini.prefix),"spins3dbc.eps");
                    fin_coq = fopen_errchk (outfilename, "w");
                     sps.eps3d(fin_coq,text,inputpars.cs.abc,inputpars.cs.r,x,y,z,6,(*magmom));
                    fclose (fin_coq);
   strcpy(outfilename+11+strlen(ini.prefix),"spins.eps");
                    fin_coq = fopen_errchk (outfilename, "w");
                     sps.eps(fin_coq,text);
   fclose (fin_coq);
delete[]x;delete []y; delete []z;
  //sps.display(text);
delete []mq;
delete magmom;
if(ini.verbose==1){printf(".. calculating physprops finished\n");}
}
}

// ******************************************************************************************
// for exchange striction - load exchange striction parameters into ip and store _file
// returns true if successful
bool parload(par *& ip,char * iniprefix, const char * filename, int & verbose,par & inputpars, par * ipx = NULL)
{ char prefix [MAXNOFCHARINLINE];prefix[0]='\0';
  FILE * fin=NULL; 
  strcpy(prefix,iniprefix);strcpy(prefix+strlen(iniprefix),filename);
 fin=fopen(prefix,"rb"); if(fin==NULL)strcpy(prefix,filename); else  fclose(fin);
 fin=fopen(prefix,"rb");
 if(fin!=NULL){if(verbose==1){printf("reading parameters from file %s\n",prefix);}
               ip= new par(prefix,verbose);  
// here save single ion property files to results
  strcpy(prefix,"./results/_");strcpy(prefix+11,iniprefix);
  strcpy(prefix+11+strlen(iniprefix),filename);(*ip).save(prefix,0);
  fclose(fin);
   // check if inputpars abc nofatoms  atomic positions sipffilenames nofcomponents  agree with
  // ipx y z
 // check if ini ipx and ipy and ipz have the same paranz for each neighbour
 // operator ~ returns 8 7 6 5 4 3 2 1 0depending on agreement of
 //  8 abc 7 nofatoms 6 atomic positions 5 sipffilenames 4 nofcomponents 3 nofneighbours disagreement
 //  2 neighbour position 1 interaction parmeter disagreement i.e. 0 is perfect match
 if((inputpars!=(*ip))>3){fprintf(stderr,"# Error - %s does not match mcphas.j in nofcomponents, sipffilenames, atomic positions, nofatoms or lattice \n",filename);exit(1);}
  if(ipx!=NULL){
  if(((*ipx)!=(*ip))>1){fprintf(stderr,"# Error - mcphas.djdx / mcphas.djdeps1 does not match %s in nofneighbours or neighbour positions\n",filename);exit(1);}
   } 
  if(verbose)fprintf(stdout,"# strain due to derivatives of 2ion interactions in %s will be calculated\n",filename);
  return true;
 }   else   return false; 
} 