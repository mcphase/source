 // *************************************************************************
 // ************************ spincf *************************************
 // *************************************************************************
// methods for class spincf 
#include <martin.h>
#include <complex>
#include <array>
#include "spincf.hpp"
#include "density.hpp"
#include "jjjpar.hpp"

#define MAXNOFSPINS  200
#define SMALLSPINDIFF 0.03
#define NOMORE  100        // maximum number of atoms to plot in jvx file
// output functions
#include "spincf_out.cpp"
#include "spincf_jvx.cpp"

int spincf::spequal(Vector a,Vector b)
{// in this function we look if two spins are equal or not (used in order to compare or reduce
 // spinconfigurations
 //if(a*b/Norm(a)/Norm(b)<COSINE){return false;} // this is by the inner product

 //this is by looking if any of the components of the 2 spins have different signs
 int i;
 for (i=a.Lo();i<=a.Hi();++i)
 {if (fabs(a(i))>SMALLSPINDIFF||fabs(b(i))>SMALLSPINDIFF)
  {if(signum(a(i))!=signum(b(i))){return false;}
  }
 }
return true;
}

// returns momentum of ion [i=na,j=nb,k=nc] 
Vector & spincf::m(int & na, int & nb, int & nc)
{ return mom[in(na,nb,nc)];  // return <J(ijk)>
}

// the same but for spin number "i"
Vector & spincf::mi(int & i)
{ return mom[i];
}

Vector spincf::moment(int & i,int & j,int & k,int & l) // returns moment of atom l (1,nofcomponents)
{Vector xyz(1,nofcomponents);
 int m;
 for(m=1;m<=nofcomponents;++m){xyz(m)=mom[in(i,j,k)](nofcomponents*(l-1)+m);}
 return xyz;
}

// (Slow) Fourier Transform of momentumconfiguration <I> 
void  spincf::FT(ComplexVector * mq)
{int i,j,k,l;
 int qh,qk,ql;
    complex<double> piq(0,2*3.1415926535),g;
  for(qh=0;qh<na();++qh){for(qk=0;qk<nb();++qk){for(ql=0;ql<nc();++ql)
     {mq[in(qh,qk,ql)]=0;
     for(i=0;i<na();++i){for(j=0;j<nb();++j){for(k=0;k<nc();++k)
      { g=exp(piq*((double)qh*i/na()+(double)qk*j/nb()+(double)ql*k/nc()));
	for (l=1;l<=nofcomponents*nofatoms;++l) {int u=i+1,v=j+1,w=k+1;
          mq[in(qh,qk,ql)](l)+=g*m(u,v,w)(l);}
      }}}
//      fprintf(stdout,"%g %g %g %g %g \n",qh,qk,ql,imag(mq[in(qh,qk,ql)](1)),real(mq[in(qh,qk,ql)](1)));
     }}}
 int n0=0;
 int a=na(),b=nb(),c=nc();
 for (qk=1;qk<=nb();++qk)
 {for (ql=1;ql<=nc();++ql) mq[in(a,qk,ql)]=mq[in(n0,qk,ql)];}
 for (qh=1;qh<=na();++qh)
 {for (ql=1;ql<=nc();++ql) mq[in(qh,b,ql)]=mq[in(qh,n0,ql)];}
 for (qh=1;qh<=na();++qh)
 {for (qk=1;qk<=nb();++qk) mq[in(qh,qk,c)]=mq[in(qh,qk,n0)];}
 mq[in(a,b,c)]=mq[in(n0,n0,n0)];
 return;
}

// get index ijk=iv(1-3)  of spinconfiguration number in 
int * spincf::ijk(int & in)
{div_t result; result=div(in,mxb*mxc); 
 iv[1]= result.quot;
 result=div(result.rem,mxc);
 iv[2]= result.quot;
 iv[3]= result.rem;
 return iv;}

// the inverse: get number of spin from indizes i,j,k
int spincf::in(int  i, int  j, int  k)
{while (i>nofa)i-=nofa;
 while (j>nofb)j-=nofb;
 while (k>nofc)k-=nofc;
 return ((i*mxb+j)*mxc+k);
}

// this subtracts n2 if n1>n2
int spincf::mod(int & n1,int & n2)
{if (n1>n2) return n1-n2;
 else return n1;
}

// return number of spins
int spincf::n()
{return (nofa*nofb*nofc);
}
int spincf::na()
{return nofa;
}
int spincf::nb()
{return nofb;
}
int spincf::nc()
{return nofc;
}


Vector spincf::totalJ() // returns total moment <J>
{Vector ret(1,nofcomponents);
 ret=0;
 int i,j,k,l,m; 
 for (i=1;i<=nofa;++i)
 { for (j=1;j<=nofb;++j)
    {for (k=1;k<=nofc;++k)
     {for (m=1;m<=nofcomponents;++m)
      {for (l=1;l<=nofatoms;++l)
       { ret(m)+=mom[in(i,j,k)](nofcomponents*(l-1)+m);
       }      
      }    
     }
    }
 }     
 ret/=n()*nofatoms;
 return ret;
}


// invert all spins (AND higher order moments)
void spincf::invert()
{
 int i,j,k; 
 for (i=1;i<=nofa;++i)
 { for (j=1;j<=nofb;++j)
   {for (k=1;k<=nofc;++k)
    {mom[in(i,j,k)]= -mom[in(i,j,k)];}
   }
 }  
}

int spincf::in(int i, int  j, int  k,int & oa,int & ob,int & oc,int & oxb,int & oxc)
{while (i>oa)i-=oa;
 while (j>ob)j-=ob;
 while (k>oc)k-=oc;
 return ((i*oxb+j)*oxc+k);
}

// extend spinconfiguration  to ia ib ic times the original one periodically enlarging supercell
void spincf::extend(int & ia,int & ib,int & ic)
{ 
  epsilon=0;
  int oa=nofa,ob=nofb,oc=nofc;
  int oxb=mxb,oxc=mxc;
  nofa*=ia; nofb*=ib; nofc*=ic;
  mxa=nofa+1; mxb=nofb+1; mxc=nofc+1;
  int l;int i,j,k;
  Vector * mn;
//dimension arrays
  mn = new Vector[mxa*mxb*mxc+1];for(l=0;l<=mxa*mxb*mxc;++l){mn[l]=Vector(1,nofcomponents*nofatoms);}
  if (mn == NULL){fprintf (stderr, "Out of memory\n");exit (EXIT_FAILURE);} 
  for(int ii=1;ii<=ia;++ii)
  for(int jj=1;jj<=ib;++jj)
  for(int kk=1;kk<=ic;++kk) 
 for (i=1;i<=nofa;++i)
 { for (j=1;j<=nofb;++j)
   {for (k=1;k<=nofc;++k)
    {int a=i+oa*(ii-1),b=j+ob*(jj-1),c=k+oc*(kk-1);
     mn[in(a,b,c)]= mom[in(i,j,k,oa,ob,oc,oxb,oxc)];
    }
   }
 } 
 
delete []mom;
mom=mn;


}


// reduce spinconfiguration if it is periodic
// returns 1 if successful, 0 if no reduction is possible
int spincf::reduce()
{int perprob,nn,pp,j,k,success=0;
 div_t result;

//reduce nofa
pp=(int)integer(nofa/2);
for (perprob=1;perprob<=pp;++perprob)
  {result=div(nofa,perprob);
   if (result.rem==0)
    {
     for (j=1;j<=nofb;++j)
      {for (k=1;k<=nofc;++k)
       {for (nn=1;nn<=nofa-perprob;++nn)
        {int nnp=nn+perprob;if (!spequal(mom[in(nn,j,k)],mom[in(nnp,j,k)])){goto nexta;}
	 if(nn==nofa-perprob&&j==nofb&&k==nofc)
        	{this->nofa=perprob;
	// here we could reduce the memory of this confuration
	// however for the moment we leave it for it does not disturb
                 success=1;
	         goto reduceda;
	        }  
	}
       }
      } 	
    }
nexta:;
  }
reduceda:


//reduce nofb
pp=(int)integer(nofb/2);
for (perprob=1;perprob<=pp;++perprob)
  {result=div(nofb,perprob);
   if (result.rem==0)
    {
     for (j=1;j<=nofa;++j)
      {for (k=1;k<=nofc;++k)
       {for (nn=1;nn<=nofb-perprob;++nn)
        {int nnp=nn+perprob;if(!spequal(mom[in(j,nn,k)],mom[in(j,nnp,k)])){goto nextb;}
	 if(nn==nofb-perprob&&j==nofa&&k==nofc)
        	{this->nofb=perprob;
	// here we could reduce the memory of this confuration
	// however for the moment we leave it for it does not disturb
                 success=1;
	         goto reducedb;
	        }  
	}
       } 	
      }
    }
nextb:;
  }    
reducedb:
//reduce nofc
pp=(int)integer(nofc/2);
for (perprob=1;perprob<=pp;++perprob)
  {result=div(nofc,perprob);
   if (result.rem==0)
    {
     for (j=1;j<=nofa;++j)
      {for (k=1;k<=nofb;++k)
       {for (nn=1;nn<=nofc-perprob;++nn)
        {int nnp=nn+perprob;if(!spequal(mom[in(j,k,nn)],mom[in(j,k,nnp)])){goto nextc;}
	 if(nn==nofc-perprob&&j==nofa&&k==nofb)
        	{this->nofc=perprob;
	// here we could reduce the memory of this confuration
	// however for the moment we leave it for it does not disturb
                 success=1;
	         return success;
	        }  
	}
       }
      } 	
    }
nextc:;
  }

return success;
}


  
// create spinconfig from qvector, momentq0
// n1 n2 n3 .. periodicity of supercell
// nettom .... saturation moment (positive)
// qvector ... wave vector in units of reciprocal lattice
// momentq0 .. ferromagnetic component (between 0 and 1)
// phi ....... phase (for each component)
void spincf::spinfromq (int & n1,int & n2, int & n3,Vector & qvector,Vector & nettom, 
       Vector & momentq0, Vector & phi)
{ int rra,rrb,rrc,qv;
  qv=1; // evtl koennte hier noch ein vorzeichen uebergeben werden (sodass nettom positiv)
  Vector rr(1,3);
  delete []mom;
  epsilon=0;
  nofa=n1; nofb=n2; nofc=n3;
  mxa=n1+1; mxb=n2+1; mxc=n3+1;
  int l;
//dimension arrays
  mom = new Vector[mxa*mxb*mxc+1];for(l=0;l<=mxa*mxb*mxc;++l){mom[l]=Vector(1,nofcomponents*nofatoms);}
  if (mom == NULL){fprintf (stderr, "Out of memory\n");exit (EXIT_FAILURE);} 

// fill spinconfiguration with values
   for (rra=1;rra<=nofa;++rra)
     { for (rrb=1;rrb<=nofb;++rrb)
        {for (rrc=1;rrc<=nofc;++rrc)
             	{rr(1)=rra-1;rr(2)=rrb-1;rr(3)=rrc-1;
		 for(l=1;l<=nofcomponents*nofatoms;++l)
	          {
//		  mom[in(rra,rrb,rrc)](l)=copysign(nettom(l),qv*(0.01+
//		  copysign(1.0,momentq0(l)+cos(phi(l)+qvector*2.0*3.1415926535*rr)))
//				                    )                    ;	
		  mom[in(rra,rrb,rrc)](l)=nettom(l)*qv*(0.01+
		  momentq0(l)+cos(phi(l)+qvector*2.0*3.1415926535*rr))
				                                        ;	
                  }
	         }
	}
     }
        
}




// load spinconfiguration from file returns 1 on success and 0 on failure
int spincf::load(FILE * fin_coq)	
{ int i,j,k,l,nn1,nn2;  
  char * s;
  float na[MAXNOFSPINS];
  float nb[MAXNOFSPINS];
  float nc[MAXNOFSPINS];
  na[0]=MAXNOFSPINS;
  nb[0]=MAXNOFSPINS;
  nc[0]=MAXNOFSPINS;
  long int pos = -1;
  char instr[MAXNOFCHARINLINE];
  // input comment lines 
  instr[0]='#';
   while (instr[strspn(instr," \t")]=='#') 
  {pos=ftell(fin_coq);if (pos==-1) return 0; //end of file reached
   s=fgets(instr,MAXNOFCHARINLINE,fin_coq);if (s==NULL) return 0;
  }
  j=fseek(fin_coq,pos,SEEK_SET); if (j!=0) return 0; 
// now we are after comment lines

// now determine the supercell dimension before reading the spinconfig
nn1=0;
j=0;
while ((i=inputline (fin_coq, na))!=0)  
   {for (l=1;l<=nofcomponents*nofatoms-2;++l){inputline (fin_coq, nb);}
    nn1=i;i=inputline (fin_coq, nc);++j;}
// j (nofspins in b direction)determined
if (nn1==0) return 0; // failure - no block to read 
nn2=j; 

//how much is nofc ??
for (k=0;j==nn2;++k)
  {for (j=0;(i=inputline(fin_coq,na))==nn1;++j)
   {for (l=1;l<=nofcomponents*nofatoms-2;++l){inputline (fin_coq, nb);}
    i=inputline (fin_coq, nc);}
  }

nofa=nn1;
nofb=nn2;    
nofc=k;

//  printf("# n1=%i n2=%i n3=%i\n",nofa,nofb,nofc);
  
  j=fseek(fin_coq,pos,SEEK_SET); if (j!=0) return 0;

  delete []mom;
  mxa=nofa+1; mxb=nofb+1; mxc=nofc+1;
  
//dimension arrays
  mom = new Vector[mxa*mxb*mxc+1];for(l=0;l<=mxa*mxb*mxc;++l){mom[l]=Vector(1,nofcomponents*nofatoms);}
  if (mom == NULL)
    {fprintf (stderr, "Out of memory\n");
     exit (EXIT_FAILURE);} 

 for (k=1;k<=nofc;++k)
 {for (j=1;j<=nofb;++j)
  {for (l=1;l<=nofcomponents*nofatoms;++l)
   {inputline (fin_coq, na);
    for (i=1;i<=nofa;++i)
       {mom[in(i,j,k)](l)=na[i];}
    }
   }
  if(inputline(fin_coq, na))
  {fprintf(stderr,"load spincf error - no  empty line between [001] planes");exit(EXIT_FAILURE);}  
  }       
  if(inputline(fin_coq, na))
  {fprintf(stderr,"load spincf error - no  2 empty lines after spinconfiguration");exit(EXIT_FAILURE);}  
         
 return 1;
}

// take vector dd and calculate nearest atom in spinconfiguration
double spincf::nndist(float * x, float * y, float * z,Vector & abc,Matrix & p,Vector &dd)
{int i,j,k,l;double d,mindist=1e10;Vector ddl(1,3);Vector dd0(1,3);
 Matrix abc_in_ijk(1,3,1,3); get_abc_in_ijk(abc_in_ijk,abc);

 for(i=-1;i<=1;++i)for(j=-1;j<=1;++j)for(k=-1;k<=1;++k)for(l=1;l<=nofatoms;++l)
 {dd0(1)=x[l];
  dd0(2)=y[l];
  dd0(3)=z[l];
  ddl=abc_in_ijk*dd0;
  ddl+=p.Column(1)*((double)(i-1)/nofa)+p.Column(2)*((double)(j-1)/nofb)+p.Column(3)*((double)(k-1)/nofc);
  d=Norm(dd-ddl);if(d>0.0001&&d<mindist)mindist=d;
 }
return mindist;
}

Vector spincf::pos(int & i, int & j, int & k, int & l,Vector & abc,Matrix & r,float * x,float *y,float*z)
{//returns position 
 // of atom l at lattice site (i j k) (Angstrom) as vector components in Euclidean ijk coordinate system
 // where i j k are defined by  j||b, k||(a x b) and i normal to k and j
Vector dd(1,3),dd0(1,3);
if(l>nofatoms){fprintf(stderr,"Error spincf.cpp::pos - index l > nofatoms\n");exit(1);}
  Matrix p(1,3,1,3);
  calc_prim_mag_unitcell(p,abc,r);
  Matrix abc_in_ijk(1,3,1,3); get_abc_in_ijk(abc_in_ijk,abc);
         dd0(1)=x[l];
         dd0(2)=y[l];
         dd0(3)=z[l];
         dd=abc_in_ijk*dd0;
         dd+=p.Column(1)*((double)(i-1)/nofa)+p.Column(2)*((double)(j-1)/nofb)+p.Column(3)*((double)(k-1)/nofc);
return dd;
}

Vector spincf::pos(int & i, int & j, int & k, int & l,cryststruct & cs)
//returns position of atom l at lattice site (i j k) (Angstrom)
                      // as vector components in Euclidean ijk coordinate system
                      // defined by  j||b, k||(a x b) and i normal to k and j
{if(cs.nofatoms!=nofatoms){fprintf(stderr,"Error spincf.cpp::pos nofatoms=%i not equal to cs.nofatoms=%i\n",nofatoms,cs.nofatoms);exit(1);}
return pos(i,j,k,l,cs.abc,cs.r,cs.x,cs.y,cs.z);

}

Vector spincf::pos_dabc(int & i, int & j, int & k, int & l,cryststruct & cs)
                      //returns position of atom l at lattice site (i j k) 
                      // as vector components  refering to lattice vectors abc
{Vector dd(1,3),dd0(1,3);
 if(cs.nofatoms!=nofatoms){fprintf(stderr,"Error spincf.cpp::pos_dabc nofatoms not equal to cs.nofatoms\n");exit(1);}
        dd0=pos(i,j,k,l,cs.abc,cs.r,cs.x,cs.y,cs.z);
         Matrix abc_in_ijk(1,3,1,3); get_abc_in_ijk(abc_in_ijk,cs.abc);
         dd=abc_in_ijk.Inverse()*dd0;
 return dd;
}    
Vector spincf::pos_dr123 (int & i, int & j, int & k, int & l,cryststruct & cs)
                      //returns position of atom l at lattice site (i j k) as
                      // vector components refering to primitive lattice vectors r1 r2 r3
{Vector dd(1,3),dd0(1,3);
  Matrix p(1,3,1,3);
if(l>nofatoms){fprintf(stderr,"Error spincf.cpp::pos - index l > nofatoms\n");exit(1);}
if(cs.nofatoms!=nofatoms){fprintf(stderr,"Error spincf.cpp::pos_dr123 nofatoms not equal to cs.nofatoms\n");exit(1);}

  calc_prim_mag_unitcell(p,cs.abc,cs.r);
  Matrix abc_in_ijk(1,3,1,3); get_abc_in_ijk(abc_in_ijk,cs.abc);
         dd0(1)=cs.x[l];
         dd0(2)=cs.y[l];
         dd0(3)=cs.z[l];
         dd=abc_in_ijk*dd0;
         dd+=p.Column(1)*((double)(i-1)/nofa)+p.Column(2)*((double)(j-1)/nofb)+p.Column(3)*((double)(k-1)/nofc);
         dd0=p.Inverse()*dd;dd0(1)*=nofa;dd0(2)*=nofb;dd0(3)*=nofc;
return dd0;
}

Vector spincf::asVector()
 // returns spincf as a n-component vector 
{Vector ret(1,n()*nofcomponents*nofatoms);
 int i=0;
  for (int rra=1;rra<=nofa;++rra)
     for (int rrb=1;rrb<=nofb;++rrb)
        for (int rrc=1;rrc<=nofc;++rrc)
             	for(int l=1;l<=nofcomponents*nofatoms;++l)
	          {++i; ret(i)=m(rra,rrb,rrc)(l);}
 return ret;
}

spincf spincf::symop(Matrix & A,Vector & t,Matrix & B,cryststruct & cs)
// perform symmetry operation as specified by 
   //  1) dabc'(j)=A*dabc(i)+t 
   //             dabc' must match another atom j in the supercell
   //             for all atoms i=1,...,n (3x3 Matrx A and translation Vector t)
   //  2) moment'(j)=B*moment(i)
   // returns a new spinfconf with transformed
   // moments, yields error  if applying this transformation
   // does not create a match onto the supercell (i.e. the transformation
   // is not a symmetry operation of the crystal super structure)
  {spincf copy=*this;Vector dr123(1,3),dabcd(1,3),dabc(1,3),dr123d(1,3),dd(1,3),md(1,nofcomponents);
       copy*=0;
        Matrix abc_in_ijk(1,3,1,3); get_abc_in_ijk(abc_in_ijk,cs.abc);
        Matrix p(1,3,1,3); calc_prim_mag_unitcell(p,cs.abc,cs.r);
   for (int i=1;i<=nofa;++i)
    for (int j=1;j<=nofb;++j)
     for (int k=1;k<=nofc;++k)
      for (int l=1;l<=nofatoms;++l)
     {dabc=pos_dabc(i,j,k,l,cs);
      dabcd=A*dabc+t;bool found=false;md=B*moment(i,j,k,l);
      // check if difference between dabc and dabcd is a lattice vector of the 
        // superlattice
        // a) transform  dabcd into primitive lattice
         dd=abc_in_ijk*dabcd; // transforms to ijk ortholattice in units of A
         dr123d=p.Inverse()*dd; // dr123d are already primitive lattice coordinates 
                                // divided by nofa nofb nofc
        // b) go through all original atoms and ...
      for (int i2=1;i2<=nofa&&found==false;++i2)
       for (int j2=1;j2<=nofb&&found==false;++j2)
       for (int k2=1;k2<=nofc&&found==false;++k2)
       for(int l2=1;l2<=nofatoms&&found==false;++l2)
       {dr123=pos_dr123(i2,j2,k2,l2,cs);
           //  ... divide also dr123 by supercell dimension na nb nc
        dr123(1)/=nofa;
        dr123(2)/=nofb;
        dr123(3)/=nofc;
        // c) take difference modulo 1
       if(fabs(remainder(dr123(1)-dr123d(1),1))+
          fabs(remainder(dr123(2)-dr123d(2),1))+
          fabs(remainder(dr123(3)-dr123d(3),1))<0.0001)
        {found=true;
         //copy.moment(i2,j2,k2,l2)=md;
        for(int m=1;m<=nofcomponents;++m){copy.m(i2,j2,k2)(nofcomponents*(l2-1)+m)=md(m);} 
        }
       }
       if(found==false)
        {dr123=pos_dr123(i,j,k,l,cs);
         fprintf(stderr,"Error: no matching atom found for atom at (%g,%g,%g)-->(%g,%g,%g)\n\
            supercell coordinates: (%g,%g,%g)-->(%g,%g,%g)\n",
         dabc(1),dabc(2),dabc(3),dabcd(1),dabcd(2),dabcd(3),
          dr123(1),dr123(2),dr123(3),dr123d(1),dr123d(2),dr123d(3));exit(EXIT_FAILURE);}
     }
   return copy;
  }
   
/**************************************************************************/

//zuweisung
spincf & spincf::operator= (const spincf & op2)
{if(this!=&op2){ // this is to avoid problems when copying to itself !!
 int i,j,k;
 nofa=op2.nofa; nofb=op2.nofb; nofc=op2.nofc;
 mxa=op2.mxa; mxb=op2.mxb; mxc=op2.mxc;
 nofatoms=op2.nofatoms;
 wasstable=op2.wasstable;
 nofcomponents=op2.nofcomponents;
  epsilon=Vector(1,6);
  epsilon=op2.epsilon;
  delete []mom;
//dimension arrays
  mom = new Vector[mxa*mxb*mxc+1];for(k=0;k<=mxa*mxb*mxc;++k){mom[k]=Vector(1,nofcomponents*nofatoms);}
  if (mom == NULL)
    {fprintf (stderr, "Out of memory\n");
      exit (EXIT_FAILURE);}
  for (i=1;i<=nofa;++i)
  {for (j=1;j<=nofb;++j)
    {for (k=1;k<=nofc;++k)
     {mom[in(i,j,k)]=op2.mom[in(i,j,k)];} 
    }
  }  
}
  return *this;
}

//addition
void spincf::add (spincf & op1, const spincf & op2)
{int i,j,k;
 if (op1.nofa!=op2.nofa||op1.nofb!=op2.nofb||op1.nofc!=op2.nofc||op1.nofatoms!=op2.nofatoms||op1.nofcomponents!=op2.nofcomponents)
 {fprintf (stderr,"Error in adding spincfonfigurations - not equal dimension\n");
 exit (EXIT_FAILURE);}
 for (i=1;i<=op1.nofa;++i)
  {for (j=1;j<=op1.nofb;++j)
    {for (k=1;k<=op1.nofc;++k)
     {op1.mom[op1.in(i,j,k)]+=op2.mom[op1.in(i,j,k)];} 
    }
  }           
}

spincf spincf::operator + (const spincf & op2)
{
    spincf copy = *this;
    add(copy, op2);
    return copy;
}

spincf & spincf::operator += (const spincf & op2) {
     add(*this, op2); 
     return (*this);
}

// multiplication of spinconfiguration with constant
void spincf::multiply (spincf& op1, const double factor)
{int i,j,k;
  for (i=1;i<=op1.nofa;++i)
  {for (j=1;j<=op1.nofb;++j)
    {for (k=1;k<=op1.nofc;++k)
     {op1.mom[op1.in(i,j,k)] *= factor;
      } 
    }
  }  
}

spincf spincf::operator * (const double factor)
{
    spincf copy = *this;
    multiply(copy, factor);
    return copy;
}

spincf & spincf::operator *= (const double factor) {
     multiply(*this, factor); 
     return (*this);
}



//vergleichsoperator
int spincf::operator==(spincf & op1)
{//untersuchen der periodizitaet
int nna,nnb,nnc,chka,chkb,chkc,ma,mb,mc;
if (nofatoms!=op1.nofatoms||nofa!=op1.nofa||nofb!=op1.nofb||nofc!=op1.nofc) return 0;
// vergleichen der spins unter zuhilfename von spequal
for (chka=1;chka<=nofa;++chka)
 {for (chkb=1;chkb<=nofb;++chkb)
    {for (chkc=1;chkc<=nofc;++chkc)
    
     {for (nna=1;nna<=nofa;++nna)
         {for (nnb=1;nnb<=nofb;++nnb)
	     {for (nnc=1;nnc<=nofc;++nnc)
              {int nns=nna+chka;ma=mod(nns,nofa);
	       nns=nnb+chkb;mb=mod(nns,nofb);
	       nns=nnc+chkc;mc=mod(nns,nofc);
               if (!spequal(mom[in(nna,nnb,nnc)],op1.mom[op1.in(ma,mb,mc)]))
                  {goto nextchk;}
	       if (nna==nofa&&nnb==nofb&&nnc==nofc) return 1;
               }
	      }
	  }     	  
nextchk: ;
     }
    }
  }    
   
return 0; //not equal
}

#include <cmath>
#include <limits>

Vector spincf::normalizedCollinearityIndex()
{
    Matrix A(1, 3, 1, 3);
    A = 0.0;

    Vector total(1, 3);
    total = 0.0;

    int count = 0;

    for (int i = 1; i <= nofa; ++i) {
        for (int j = 1; j <= nofb; ++j) {
            for (int k = 1; k <= nofc; ++k) {
                const Vector& stored = mom[in(i, j, k)];

                for (int atom = 1; atom <= nofatoms; ++atom) {
                    const int offset = nofcomponents * (atom - 1);

                    double v[3] = {
                        stored(offset + 1),
                        stored(offset + 2),
                        stored(offset + 3)
                    };

                    const double norm2 =
                        v[0]*v[0] + v[1]*v[1] + v[2]*v[2];

                    if (norm2 == 0.0)
                        continue;

                    const double norm = std::sqrt(norm2);

                    // Keep the signed total moment to choose the axis sign.
                    for (int a = 0; a < 3; ++a) {
                        total(a + 1) += v[a];
                        v[a] /= norm;
                    }

                    // A = sum of unit-moment outer products.
                    for (int a = 0; a < 3; ++a)
                        for (int b = 0; b < 3; ++b)
                            A(a + 1, b + 1) += v[a] * v[b];

                    ++count;
                }
            }
        }
    }

    Vector result(1, 3);
    result = 0.0;

    if (count == 0)
        return result;  // No nonzero moments: return the zero vector.

    Matrix eigenvectors = A;
    Vector eigenvalues(1, 3);
    EigenSystemSymmetric(eigenvectors, eigenvalues);

    // Find the largest eigenvalue and its eigenvector.
    int largest = 1;
    for (int a = 2; a <= 3; ++a) {
        if (eigenvalues(a) > eigenvalues(largest))
            largest = a;
    }

    // This assumes EigenSystemSymmetric stores eigenvectors as columns.
    double axis[3] = {
        eigenvectors(1, largest),
        eigenvectors(2, largest),
        eigenvectors(3, largest)
    };

    const double axisNorm =
        std::sqrt(axis[0]*axis[0] + axis[1]*axis[1] + axis[2]*axis[2]);

    if (axisNorm == 0.0)
        return result;

    for (int a = 0; a < 3; ++a)
        axis[a] /= axisNorm;

    // Choose the sign to point along the total moment where possible.
    double dot = axis[0]*total(1) + axis[1]*total(2) + axis[2]*total(3);

    if (dot < 0.0) {
        for (int a = 0; a < 3; ++a)
            axis[a] = -axis[a];
    } else if (dot == 0.0) {
        // If the net moment cannot choose the sign, make the first
        // nonzero axis component positive for a deterministic result.
        for (int a = 0; a < 3; ++a) {
            if (axis[a] != 0.0) {
                if (axis[a] < 0.0) {
                    for (int b = 0; b < 3; ++b)
                        axis[b] = -axis[b];
                }
                break;
            }
        }
    }

    const double lambdaMax = eigenvalues(largest);
    double collinearity =
        (3.0 * lambdaMax / static_cast<double>(count) - 1.0) / 2.0;

    // Guard against tiny floating-point excursions outside [0,1].
    if (collinearity < 0.0) collinearity = 0.0;
    if (collinearity > 1.0) collinearity = 1.0;

    for (int a = 0; a < 3; ++a)
        result(a + 1) = collinearity * axis[a];

    return result;
}

double spincf::squareUp()
{
    double sumAmplitude = 0.0;
    double sumAmplitudeSquared = 0.0;
    int count = 0;

    for (int i = 1; i <= nofa; ++i) {
        for (int j = 1; j <= nofb; ++j) {
            for (int k = 1; k <= nofc; ++k) {
                const Vector& stored = mom[in(i, j, k)];

                for (int atom = 1; atom <= nofatoms; ++atom) {
                    const int offset = nofcomponents * (atom - 1);

                    const double x = stored(offset + 1);
                    const double y = stored(offset + 2);
                    const double z = stored(offset + 3);

                    const double amplitude =
                        std::sqrt(x*x + y*y + z*z);

if (amplitude == 0.0)
    continue;  // Exclude nonmagnetic atom.

sumAmplitude += amplitude;
sumAmplitudeSquared += amplitude * amplitude;
                    ++count;
                }
            }
        }
    }

    if (count <= 1 || sumAmplitudeSquared == 0.0)
        return std::numeric_limits<double>::quiet_NaN();

    const double participationRatio =
        (sumAmplitude * sumAmplitude) / sumAmplitudeSquared;

    double result =
        (participationRatio - 1.0) / static_cast<double>(count - 1);

    // Clamp small roundoff excursions to [0,1].
    if (result < 0.0) result = 0.0;
    if (result > 1.0) result = 1.0;

    return result;
}


double spincf::spinChiralityMagnitude()
{
    std::vector<std::array<double, 3>> spins;

    for (int i = 1; i <= nofa; ++i) {
        for (int j = 1; j <= nofb; ++j) {
            for (int k = 1; k <= nofc; ++k) {
                const Vector& stored = mom[in(i, j, k)];

                for (int atom = 1; atom <= nofatoms; ++atom) {
                    const int offset = nofcomponents * (atom - 1);

                    double x = stored(offset + 1);
                    double y = stored(offset + 2);
                    double z = stored(offset + 3);

                    const double norm = std::sqrt(x*x + y*y + z*z);
                    if (norm == 0.0)
                        continue;  // Exclude nonmagnetic atoms.

                    const std::array<double, 3> u = {{x / norm, y / norm, z / norm}};
                   spins.push_back(u);

                }
            }
        }
    }

    const std::size_t n = spins.size();
    if (n < 3)
        return 0.0;

    double sum = 0.0;
    std::size_t triples = 0;

    for (std::size_t a = 0; a < n; ++a) {
        for (std::size_t b = a + 1; b < n; ++b) {
            for (std::size_t c = b + 1; c < n; ++c) {
                const auto& u = spins[a];
                const auto& v = spins[b];
                const auto& w = spins[c];

                // u dot (v cross w)
                const double scalarChirality =
                    u[0] * (v[1]*w[2] - v[2]*w[1]) +
                    u[1] * (v[2]*w[0] - v[0]*w[2]) +
                    u[2] * (v[0]*w[1] - v[1]*w[0]);

                sum += std::abs(scalarChirality);
                ++triples;
            }
        }
    }

    return triples ? sum / static_cast<double>(triples) : 0.0;
}

//constructors
//from n1xn2xn3 unit cells with na number in the cryst. basis and nc number of components of the spin of each atom
spincf::spincf (int  n1,int  n2,int  n3,int na,int  nc)
{ wasstable=0;
  int l;epsilon=Vector(1,6);epsilon=0;
  nofa=n1;nofb=n2;nofc=n3;
   mxa=nofa+1; mxb=nofb+1; mxc=nofc+1;
  nofatoms=na;
  nofcomponents=nc;
//dimension arrays
  mom = new Vector[mxa*mxb*mxc+1];
  for(l=0;l<=mxa*mxb*mxc;++l){mom[l]=Vector(1,nofcomponents*nofatoms);mom[l]=0;}
  if (mom == NULL)
    { fprintf (stderr, "Out of memory\n");
      exit (EXIT_FAILURE);} 
}

//kopier-konstruktor
spincf::spincf (const spincf & p)
{ int i,j,k;
  nofa=p.nofa;nofb=p.nofb;nofc=p.nofc;
  mxa=p.mxa; mxb=p.mxb; mxc=p.mxc;
  wasstable=p.wasstable;
  nofatoms=p.nofatoms;
  nofcomponents=p.nofcomponents;
  epsilon=Vector(1,6);
  epsilon=p.epsilon;
//dimension arrays
  mom = new Vector[mxa*mxb*mxc+1];for(k=0;k<=mxa*mxb*mxc;++k){mom[k]=Vector(1,nofcomponents*nofatoms);}
  if (mom == NULL)
    {
      fprintf (stderr, "Out of memory\n");
      exit (EXIT_FAILURE);
    } 
 for (i=1;i<=nofa;++i)
  {for (j=1;j<=nofb;++j)
    {for (k=1;k<=nofc;++k)
     {mom[in(i,j,k)]=p.mom[in(i,j,k)];} 
    }
  }           

}


//destruktor
spincf::~spincf ()
{//printf("hello destruktor spincf\n");  
  delete []mom;
//printf("hello destruktor spincf\n");  
}


