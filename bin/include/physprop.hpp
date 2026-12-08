// class physprop for the storage of the physical properties
// of the system at given H and T

#ifndef PHYSPROP
#define PHYSPROP

#include <memory>
#include <algorithm>
#include <cstddef>

#include<par.hpp>
#include<inipar.hpp>
#include<martin.h>
#include<spincf.hpp>
#include<mfcf.hpp>

class physproperties
{
  private:
 int washere,nofspincorr;
 cryststruct cs;
  public:
int j;  // index of spinstructure

// external paramters
float x,y; // phasediagramm labels  
double T; // temperature
Vector Hint; // the vector Hint stored in physprop refers always to the 
             // internal field in the sample 
 // moment and H field and electrical polarisation (Pel0 refers to 
 // structural (probably not measurable) polarisation in case of lack of inversion symmetry,
 // Pel is the induced polarisation)

// observables
double cv; // specific heat
Vector m,mabc,Pel,Pelabc,Pel0,Pelabc0,totalJ; 
Matrix cel,chi;
double fe;
double u; // free energy and mag energy per ion
double Eelastic; // elastic energy per ion in meV
double Estress; // external stress energy per ion in meV

//needed  formcphas.meV files
double E2ion; // energy of bilinear interactions from table in mcphas.j
                 // =-sum_s Ecorrs(s)
double G; // magnetoelastic(magnetic electorns)+Gmixing(phonons) energy
Vector Hs;  //  energy expectation values of  single ion Hamiltonian <H(s)>  
            // i.e. vector 1-nofatoms: energy expectation values without mean field energy, 
           // i.e. us+sum_{\alpha=1,..,nofcomponents} H^s_{\alpha}*<I^s_{\alpha}>,
           //  (us is U returned by Icalc)
Vector Fs;  //  free energy of  single ion Hamiltonian <H(s)>  
            // i.e. vector 1-nofatoms: free energy for single ion without mean field energy, 
           // i.e. -kTlnzs+sum_{\alpha=1,..,nofcomponents} H^s_{\alpha}*<I^s_{\alpha}>
           //   =-kTlnzs+2E_{corr}^s,
           //  (lnzs is lnz returned by Icalc)
Vector Ecorrs; // correction term 0.5* sum_{\alpha=1,..,nofcomponents} H^s_{\alpha}*<I^s_{\alpha}>         
Matrix Ecorrsa; // individual corrections for each component, i.e. 0.5* H^s_{\alpha}*<I^s_{\alpha}> 
Vector Gs;  // vector 1-nofatoms: magnetoelastic or mixing energies of displacement and strain
               // i.e. G(s)=sum_{a=1}^{nofcomponents}  Gsa(a)
Matrix Gsa; // individual contribution to Gs: i.e. Gsa=-sum_{d=1,...,6}eps_d G^{da}<I^s_a>               
// ------     


int nofatoms();
int nofcomponents();

// diagnostic
int nofrepeats,noffecalccalls,nofmaxloopDiv,nofmaxspinschangeDiv;

Vector *jj,*hkli; // spin spin correlation functions
int maxnofhkls,nofhkls;
spincf  sps;
mfcf mf;
   
physproperties (int & nofspincorrs,int & maxnofhkls,cryststruct & csin);	//konstruktor
//na number of atoms in basis,nm number of spin components
physproperties (const physproperties & props);	// kopier-konstruktor

~physproperties ();		//destruktor

   // 1.  puts header for fum file columns >8 into string header
   // 2. sets or reads output column field nn -
   //  if setnn true: for all i>8 up to input nofcols ... if nnerr[i]!=0 -> increase sta according to difference 
   //                 (and finally return sta) ... then ...
   //                 set  nn[i] from saved parameters fe,u,etc. and puts into nofcols the number of output columns
   //                 puts into outstr the numbers  nn[i>8] formatted for output into mcphas.fum
   //  if setnn false: reads nn  into parameters fe, u, etc  
 // for fum file
double fumcols(float * nn,float * nnerr, int & nofcols,bool setnn,char * header,char * outstr,inipar & ini,int & ortho,par & inputpars,int & verbose);
 // for xyt file
double xytcols(float * nn,float * nnerr, int & nofcols,bool setnn,char * header,char * outstr,inipar & ini,int & verbose);
 
void update_maxnofhkls(int & mxnofhkli);
// save physical properties to output files
double save(const char * filemode, int & j,inipar & ini,par & inputpars,char * prefix);
// scroll output files and read physical properties from these if possible,
// on success return 0, otherwise
// returns 1
int read(par & inputpars,char * readprefix,inipar & ini);

Vector Pdiveps0(); // electric Polarisation in V/m
Vector mu0M();// magnetisation mu0*M(Tesla) 

// topological information for file .top
 double squareUp;           // index 0-1 on how much the spins structure is EM (squared up)
 Vector CollaxisAndIndex; // Vector indicating magnitude of collinearity (0-1) and direction
 double ChiralityMagnitude; // chirality 0-1


};



#endif
