// class of cf and exchange parameters for a given 
// crystal: corresponds to paramters given in mcphas.j
#ifndef PAR
#define PAR


#include<martin.h>
#include <string>
#include "jjjpar.hpp"
#include "cryststruct.hpp"

#define MAX_NOF_ATOMS_IN_PRIMITIVE_CRYST_UNITCELL 4000
#define SMALLCHARGE 1e-2  // |e| for checking if totalcharge is small and output polarisation P

class par
{ 
  private:
   
   
  public:
  char * filename;
  char *rems[MAX_NOF_ATOMS_IN_PRIMITIVE_CRYST_UNITCELL];
  jjjpar **jjj; // pointer of field of exchange parameter sets
  //Vector gJ;
     
  //lattice
  Matrix rez;
  cryststruct cs;

   //elastic constants in Voigt notation in meV/atom, i.e. multiply by nofatoms to get 
   // elastic energy for a crystallographic primitive unit cell as described by
   // mcphas.j
   Matrix Cel,CelInv;

   // sum of charges 
   double totalcharge;   

  //jjjpar 
   
   void load(const char *filejjj,int verbose);	//konstruktor
   par (const char *filejjj,int verbose=0);	//konstruktor
   par (const char *filejjj,char * pref);	//konstruktor
   par (Vector abc,int  nofcompi); // simple contructor: needed in clusterize
   par (const par & pars);	// kopier-konstruktor
   
~par ();		//destruktor

int newatom(jjjpar * p); //creates new atom from an existing and returns its index
                         // leaves existing atoms indices unchanged
int delatom(int  n, int verbose=0); //removes atom n and returns new nofatoms
int delatom(int  n, Matrix & distribute,int verbose=0); //removes atom n and returns new nofatoms
// if n<0 then atom number |n| is removed and also all interactions of other atoms
// with this atom are removed from the interaction table 
// if n>0 interactions with the other atoms are kept and transferred to 
// a group of atoms (numbers given in column 1 of distribute) with 
// coefficients given in col 2 of distribute. Only interactions
// with atoms given in column 1 of distribute are removed completely.
// Attention: sublattice index is not changed by this function !
//            -- thus after running it sublattice[s] refers still to
//            original numbering with all atoms in the parameters set !

void reduce_unitcell(int & verbose);//checks every atom in the unit cell and removes
                       // any atom, which is connected to another by a lattice vector
void extend_unitcell(int & n1,int & n2,int & n3,int c1=1, int c2=1, int c3=1); 
                       // extends (primitive) unit cell
                       // by factor n1 n2 n3, renormalizes elastic constants
                       // note: c1,c2,c3 denotes the primitve subcell, which should
                       //       be heading the list of atoms in the supercell
                       
void add(par & b, int verbose); // add exchange parameters
void scale(double scalefactor,double scaleGfactor); // scale all interaction parameters by scalefactor and G by scaleGfactor
void shiftpos(Vector & dabc); // shift all atomic positions by da db dc = dabc
void sort(); // sort all interaction parameters by increasing distance
void save(FILE * fout,int noindexchange,bool pd=false,bool ps=false); // save lattice, atoms and exchange parameters to file
void print_interaction(FILE * fout,int & pa,int & pi,int & prl,int & prh,int & pcl,int & pch); 
                  // prints interaction tensor (rows prl-prh,columns pcl-pch) pi of atom pa to fout
void print_G(FILE * fout); 
                  // prints magnetoelastic interaction parameters to Fout
void save(const char * filename,int  noindexchange,bool pd = false, bool ps = false); // save lattice, atoms and exchange parameters to file
void savelattice(FILE *fout);// save lattice to file
void save(FILE *fout, int noindexchange, bool pd, bool ps,
          const std::string &metadata);
void save(const char *filename, int noindexchange, bool pd, bool ps,
          const std::string &metadata);
void savelattice(FILE *fout, const std::string &metadata);
void saveCel(FILE * file,bool inGPa); // save elastic constants to file in meV or GPa 
void saveatoms(FILE *fout);// save atom positions and properties  to file
void save_sipfs(const char *path);   //save single ion parameter files filename to path*
void remove_sipfs(const char *path);   //delete single ion parameter files filename in path*
void save_mcdiff_in (const char * program); // save structure in mcdiff.in program is program name calling this
void set_nofcomponents (int  n); //sets the number of components in the interaction vector to n
void increase_nofcomponents (int & n); //increases the number of components in the interaction vector
void decrease_nofcomponents (int & n); //decreases the number of components in the interaction vector
void remove_components(int & rml,int & rmh,int verbose =0); // decreases the number of components by removing components rml, rml+1,...,rmh


// operator!= returns 8 7 6 5 4 3 2 1 0depending on agreement of
 //  8 abc 7 nofatoms 6 atomic positions 5 sipffilenames 4 nofcomponents 3 nofneighbours disagreement
 //  2 neighbour position 1 interaction parmeter disagreement i.e. 0 is perfect match
 int operator!=(par & op2); // match

};
#endif
