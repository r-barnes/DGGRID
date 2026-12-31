////////////////////////////////////////////////////////////////////////////////
//
// test_distances.cpp: distances between cells of planar grids must be right even
//     when they don't fit in an int
//
////////////////////////////////////////////////////////////////////////////////

// DGGRID's headers are first, and <cstdlib> isn't included, since that could
// hide a use of abs(int)
#include <dglib/DgContCartRF.h>
#include <dglib/DgDmdD4Grid2D.h>
#include <dglib/DgDmdD8Grid2D.h>
#include <dglib/DgHexC1Grid2D.h>
#include <dglib/DgIVec3D.h>
#include <dglib/DgRFNetwork.h>
#include <dglib/DgSqrD4Grid2D.h>
#include <dglib/DgSqrD8Grid2D.h>

#include <iostream>
#include <string>

int failures = 0;

void check (const std::string& what, long long int found, long long int expected)
{
   if (found == expected) return;
   failures++;
   std::cout << "FAIL " << what << ": " << found << " rather than " << expected
             << std::endl;
}

////////////////////////////////////////////////////////////////////////////////
int main (void)
{
   DgRFNetwork net;
   const DgContCartRF& cart = *DgContCartRF::makeRF(net, "cart");
   const DgDiscRF2D& hex   = *DgHexC1Grid2D::makeRF(net, cart, "hex");
   const DgDiscRF2D& dmdD4 = *DgDmdD4Grid2D::makeRF(net, cart, "dmdD4");
   const DgDiscRF2D& dmdD8 = *DgDmdD8Grid2D::makeRF(net, cart, "dmdD8");
   const DgDiscRF2D& sqrD4 = *DgSqrD4Grid2D::makeRF(net, cart, "sqrD4");
   const DgDiscRF2D& sqrD8 = *DgSqrD8Grid2D::makeRF(net, cart, "sqrD8");

   // the second doesn't fit in an int
   for (const long long int n : { 7LL, (1LL << 32) + 5 }) {
      const DgIVec2D origin(0, 0), same(n, n), opposite(n, -n);
      for (const DgIVec2D& to : { same, opposite }) {
         const std::string where = " from (0, 0) to " + std::string(to);
         // moving along both axes at once is one step only if the signs match
         check("hexagons" + where, hex.dist(origin, to), to == same ? n : 2 * n);
         check("diamonds, D4" + where, dmdD4.dist(origin, to), 2 * n);
         check("diamonds, D8" + where, dmdD8.dist(origin, to), n);
         check("squares, D4" + where, sqrD4.dist(origin, to), 2 * n);
         check("squares, D8" + where, sqrD8.dist(origin, to), n);

         const DgIVec2D diff = origin.absDiffVec(to);
         check("i" + where, diff.i(), n);
         check("j" + where, diff.j(), n);
      }
      const DgIVec3D diff = DgIVec3D(0, 0, 0).absDiffVec(DgIVec3D(n, -n, n));
      check("3D i", diff.i(), n);
      check("3D j", diff.j(), n);
      check("3D k", diff.k(), n);
   }

   std::cout << (failures ? std::to_string(failures) + " checks failed"
                          : "all checks passed") << std::endl;
   return failures ? 1 : 0;
}
