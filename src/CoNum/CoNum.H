#ifndef CoNum_H_
#define CoNum_H_

#include "fvCFD.H"

namespace Foam
{
    class CoNum
    {
        public:
            // constructor
            CoNum(const fvMesh& mesh, const word fluxName="phi");

            // explicitly forbid copying and assigning
            CoNum(const CoNum&) = delete;
            CoNum& operator=(const CoNum&) = delete;

            // member functions
            void update();                  // recompute Courant
            scalar max() const;             // getter for max Courant
            scalar mean() const;            // getter for mean Courant

            scalar deltaT();
            Switch adjustTimeStep();

        private:
            // member variables
            const fvMesh& mesh_;            // reference to mesh
            const surfaceScalarField& phi_; // reference to flux field

            scalar CoNum_;                  // container for max Courant
            scalar meanCoNum_;              // container for mean Courant
            scalar maxCo_;

            scalar maxDeltaT_;
            
            // internal member functions 
            void computeCo(const scalarField& sumPhi);
            void computeMeanCo(const scalarField& sumPhi);
            void print();
    };
}

#endif
