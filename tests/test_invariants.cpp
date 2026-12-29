////////////////////////////////////////////////////////////////////////////////
//
// test_invariants.cpp: checks properties that any correct discrete global grid
//     must have, for every topology, aperture, and projection.
//
// There is no recorded output to compare with. The checks use only the spherical
// geometry defined at the top of this file, so they can find errors that DGGRID
// has always had.
//
////////////////////////////////////////////////////////////////////////////////

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <map>
#include <memory>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <dglib/DgBoundedIDGG.h>
#include <dglib/DgGeoSphRF.h>
#include <dglib/DgIDGGBase.h>
#include <dglib/DgIDGGSBase.h>
#include <dglib/DgPolygon.h>

typedef unsigned long long int CellID;

////////////////////////////////////////////////////////////////////////////////
// Spherical geometry

const double PI = std::acos(-1.0);

struct Vec { double x, y, z; };

double dot(const Vec& a, const Vec& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }

Vec cross(const Vec& a, const Vec& b)
{
   return { a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x };
}

double angle(const Vec& a, const Vec& b)
{
   const Vec c = cross(a, b);
   return std::atan2(std::sqrt(dot(c, c)), dot(a, b));
}

// Signed area of a spherical triangle (Van Oosterom & Strackee, 1983)
double triangleArea(const Vec& a, const Vec& b, const Vec& c)
{
   return 2.0 * std::atan2(dot(a, cross(b, c)), 1.0 + dot(a, b) + dot(b, c) + dot(c, a));
}

////////////////////////////////////////////////////////////////////////////////
// Reporting

int failures = 0;

void check(bool ok, const std::string& grid, const std::string& what)
{
   if (ok) return;
   failures++;
   std::cout << "FAIL " << grid << ": " << what << std::endl;
}

template <class T> std::string str(const T& x)
{
   std::ostringstream os;
   os.precision(15);
   os << x;
   return os.str();
}

////////////////////////////////////////////////////////////////////////////////
// Grids

struct GridType {
   std::string name;
   dgg::topo::DgGridTopology topology;
   dgg::topo::DgGridMetric metric;
   unsigned int aperture;
   bool isMixed43;
};

class Grid {
   public:

      Grid (const GridType& type, const std::string& proj, int res)
         : res_ (res), geo_ (*DgGeoSphRF::makeRF(net_, "geo")),
           // An arbitrary orientation, to not put anything special at the poles
           dggs_ (*DgIDGGSBase::makeRF(net_, geo_, DgGeoCoord(-33.3L, 12.3L, false),
                    47.0L, type.aperture, res + 3, type.topology, type.metric,
                    "IDGGS", proj, false, DgApSeq::defaultApSeq, type.isMixed43,
                    type.isMixed43 ? 2 : 0)) { }

      const DgIDGGSBase& dggs (void) const { return dggs_; }
      const DgIDGGBase& dgg (int res) const { return dggs_.idggBase(res); }
      const DgIDGGBase& dgg (void) const { return dgg(res_); }

      std::unique_ptr<DgLocation> cell (CellID id) const { return cell(id, res_); }
      std::unique_ptr<DgLocation> cell (CellID id, int res) const
         { return std::unique_ptr<DgLocation>(dgg(res).bndRF().locFromSeqNum(id)); }

      // the cell containing a location in any reference frame
      CellID id (DgLocation loc) const { return id(loc, res_); }
      CellID id (DgLocation loc, int res) const
      {
         dgg(res).convert(&loc);
         return dgg(res).bndRF().seqNum(loc);
      }

      Vec position (DgLocation loc) const
      {
         geo_.convert(&loc);
         const DgGeoCoord& c = *geo_.getAddress(loc);
         return { std::cos((double) c.lat()) * std::cos((double) c.lon()),
                  std::cos((double) c.lat()) * std::sin((double) c.lon()),
                  std::sin((double) c.lat()) };
      }

      std::unique_ptr<DgLocation> location (double lonDeg, double latDeg) const
      {
         return std::unique_ptr<DgLocation>(
                    geo_.makeLocation(DgGeoCoord(lonDeg, latDeg, false)));
      }

      std::vector<Vec> vertices (CellID id) const
      {
         DgPolygon poly(dgg());
         dgg().setVertices(*cell(id), poly, 0);
         std::vector<Vec> v;
         for (int i = 0; i < poly.size(); i++) v.push_back(position(poly[i]));
         return v;
      }

   private:

      int res_;
      DgRFNetwork net_;
      const DgGeoSphRF& geo_;
      const DgIDGGSBase& dggs_;
};

// Numbers the distinct vertices of a grid
class VertexIndex {
   public:
      int operator() (const Vec& v)
      {
         const double scale = 1e7;
         const std::vector<long long> key = { std::llround(v.x * scale),
                         std::llround(v.y * scale), std::llround(v.z * scale) };
         // the same vertex may round differently when found from another cell
         for (int dx = -1; dx <= 1; dx++)
            for (int dy = -1; dy <= 1; dy++)
               for (int dz = -1; dz <= 1; dz++) {
                  const auto it = ids_.find({ key[0] + dx, key[1] + dy, key[2] + dz });
                  if (it != ids_.end()) return it->second;
               }
         const int id = (int) ids_.size();
         ids_[key] = id;
         return id;
      }
      int size (void) const { return (int) ids_.size(); }
   private:
      std::map<std::vector<long long>, int> ids_;
};

////////////////////////////////////////////////////////////////////////////////
// The properties

void checkTiling (const Grid& grid, const std::string& name, CellID nCells,
                  dgg::topo::DgGridTopology topology)
{
   VertexIndex vertexIndex;
   std::map<std::pair<int, int>, std::set<CellID>> edges;
   double totalArea = 0.0;
   int nPentagons = 0;

   for (CellID id = 1; id <= nCells; id++) {
      const Vec center = grid.position(*grid.cell(id));
      const std::vector<Vec> v = grid.vertices(id);

      double area = 0.0;
      for (size_t i = 0; i < v.size(); i++) {
         const size_t j = (i + 1) % v.size();
         area += triangleArea(center, v[i], v[j]);
         const int a = vertexIndex(v[i]);
         const int b = vertexIndex(v[j]);
         edges[std::make_pair(std::min(a, b), std::max(a, b))].insert(id);
      }
      totalArea += std::fabs(area);
      if (v.size() == 5) nPentagons++;
   }

   // the cells neither overlap nor leave gaps
   check(std::fabs(totalArea / (4 * PI) - 1.0) < 1e-9, name,
         "cells cover " + str(totalArea / (4 * PI)) + " spheres");

   size_t notShared = 0;
   std::set<std::pair<CellID, CellID>> adjacent;
   for (const auto& edge : edges) {
      if (edge.second.size() != 2) {
         notShared++;
         continue;
      }
      const CellID a = *edge.second.begin();
      const CellID b = *edge.second.rbegin();
      adjacent.insert(std::make_pair(a, b));
      adjacent.insert(std::make_pair(b, a));
   }
   check(notShared == 0, name, str(notShared) + " edges are not shared by two cells");
   check(vertexIndex.size() - (long) edges.size() + (long) nCells == 2, name,
         "Euler's formula does not hold");
   check(nPentagons == (topology == dgg::topo::Hexagon ? 12 : 0), name,
         "there are " + str(nPentagons) + " pentagons");

   // neighbors are the cells that share an edge
   if (topology != dgg::topo::Triangle) {
      std::set<std::pair<CellID, CellID>> neighbors;
      for (CellID id = 1; id <= nCells; id++) {
         auto loc = grid.cell(id);
         grid.dgg().convert(loc.get());
         DgLocVector vec(grid.dgg());
         grid.dgg().setAddNeighbors(*grid.dgg().getAddress(*loc), vec);
         for (int i = 0; i < vec.size(); i++)
            neighbors.insert(std::make_pair(id, grid.id(vec[i])));
      }
      check(neighbors == adjacent, name, "neighbors are not the cells sharing an edge");
   }
}

void checkPoints (const Grid& grid, const std::string& name, CellID nCells)
{
   for (CellID id = 1; id <= nCells; id++) {
      DgLocation center(*grid.cell(id));
      DgLocation geo(center);
      grid.dggs().geoRF().convert(&geo);
      const CellID found = grid.id(geo);
      check(found == id, name, "the center of cell " + str(id) + " is in cell " + str(found));
   }

   // a cell's width is about the square root of its area
   const double width = std::sqrt(4 * PI / nCells);
   std::mt19937 rng(1);
   std::uniform_real_distribution<double> uniform(-1.0, 1.0);
   for (int i = 0; i < 2000; i++) {
      const double lon = 180.0 * uniform(rng);
      const double lat = std::asin(uniform(rng)) * 180.0 / PI;
      const auto point = grid.location(lon, lat);
      const CellID id = grid.id(*point);
      const std::string what = "the point " + str(lon) + "," + str(lat) +
                               " is given cell " + str(id);
      check(id >= 1 && id <= nCells, name, what + ", which does not exist");
      if (id < 1 || id > nCells) continue;
      const double dist = angle(grid.position(*point), grid.position(*grid.cell(id)));
      check(dist < 1.5 * width, name, what + ", " + str(dist / width) + " cell widths away");
   }
}

// The corners of cells are the points that rounding is most likely to misplace
void checkCorners (const Grid& grid, const std::string& name, CellID nCells)
{
   const double width = std::sqrt(4 * PI / nCells);
   size_t nBad = 0;
   for (CellID id = 1; id <= nCells; id++) {
      for (const Vec& corner : grid.vertices(id)) {
         const auto point = grid.location(std::atan2(corner.y, corner.x) * 180.0 / PI,
                  std::atan2(corner.z, std::hypot(corner.x, corner.y)) * 180.0 / PI);
         double nearest = PI;
         for (const Vec& v : grid.vertices(grid.id(*point)))
            nearest = std::min(nearest, angle(corner, v));
         if (nearest > 1e-6 * width) nBad++;
      }
   }
   check(nBad == 0, name, str(nBad) + " corners are given cells that do not touch them");
}

// Stepping through the cells visits them in order, in both directions
void checkIteration (const Grid& grid, const std::string& name, CellID nCells)
{
   const DgBoundedIDGG& bnd = grid.dgg().bndRF();
   DgQ2DICoord add = bnd.firstAdd();
   for (CellID id = 1; id <= nCells; id++) {
      check(bnd.seqNumAddress(add) == id, name, "stepping forwards misses cell " + str(id));
      if (id == nCells) break;
      const DgQ2DICoord previous = add;
      bnd.incrementAddress(add);
      DgQ2DICoord back = add;
      bnd.decrementAddress(back);
      check(back == previous, name, "stepping back from cell " + str(id + 1) +
            " does not give the previous one");
   }
}

// The reported intercell distance is an approximation which uses the edge of
// the icosahedron on the sphere, but it must be equally good for every grid
void checkSpacing (const Grid& grid, const std::string& name, CellID nCells,
                   dgg::topo::DgGridTopology topology)
{
   double sum = 0.0;
   int n = 0;
   for (CellID id = 1; id <= nCells; id++) {
      const Vec center = grid.position(*grid.cell(id));
      const std::vector<Vec> v = grid.vertices(id);
      for (size_t i = 0; i < v.size(); i++) {
         // the center of the neighbor across an edge is about twice as far
         // away as the edge, except for diamonds, whose centers are an edge apart
         const Vec& a = v[i];
         const Vec& b = v[(i + 1) % v.size()];
         const Vec middle = { a.x + b.x, a.y + b.y, a.z + b.z };
         sum += (topology == dgg::topo::Diamond) ? angle(a, b) : 2.0 * angle(center, middle);
         n++;
      }
   }
   const double ratio = (double) (grid.dgg().gridStats().cellDistKM() /
                                  grid.dggs().geoRF().earthRadiusKM()) / (sum / n);
   check(ratio > 0.85 && ratio < 1.1, name, "the intercell distance is " + str(ratio) +
         " times the actual one");
}

// Grids whose cells cannot be numbered are recognized
void checkCellCount (const Grid& grid, const std::string& name, int res)
{
   const DgGridStats& stats = grid.dgg(res).gridStats();
   const DgGridStats& before = grid.dgg(res - 1).gridStats();
   const double ratio = (double) (before.cellAreaKM() / stats.cellAreaKM());
   check(ratio > 2.9 && ratio < 7.1, name, "cells shrink by a factor of " + str(ratio));
   check(stats.tooManyCells() || stats.nCells() > before.nCells(), name,
         "the number of cells overflows");
   check(grid.dgg(res).bndRF().validSize() == !stats.tooManyCells(), name,
         "too many cells to number are not reported");
}

void checkHierarchy (const Grid& grid, const std::string& name, int res)
{
   const CellID nParents = grid.dgg(res).bndRF().size();
   const CellID nChildren = grid.dgg(res + 1).bndRF().size();

   std::set<std::pair<CellID, CellID>> fromParents, fromChildren;
   for (CellID id = 1; id <= nParents; id++) {
      DgLocVector vec;
      grid.dggs().setAllChildren(res, *grid.cell(id, res), vec);
      for (int i = 0; i < vec.size(); i++)
         fromParents.insert(std::make_pair(id, grid.id(vec[i], res + 1)));
   }

   for (CellID id = 1; id <= nChildren; id++) {
      const auto child = grid.cell(id, res + 1);
      DgLocVector vec;
      grid.dggs().setParents(res + 1, *child, vec);
      for (int i = 0; i < vec.size(); i++)
         fromChildren.insert(std::make_pair(grid.id(vec[i], res), id));
   }

   std::set<CellID> covered;
   for (const auto& link : fromParents) covered.insert(link.second);
   check(covered.size() == nChildren, name, "some cells are nobody's child");

   std::vector<std::pair<CellID, CellID>> diff;
   std::set_symmetric_difference(fromParents.begin(), fromParents.end(),
            fromChildren.begin(), fromChildren.end(), std::back_inserter(diff));
   check(diff.empty(), name, "parents and children disagree about " + str(diff.size()) +
         " of " + str(fromParents.size()) + " links");
}

// Converting a point through another reference frame gives the same result as
// converting it directly
void checkConversions (const Grid& grid, const std::string& name)
{
   const DgIDGGBase& dgg = grid.dgg();
   std::mt19937 rng(2);
   std::uniform_real_distribution<double> uniform(-1.0, 1.0);
   const double tol = 1e-9;
   for (int i = 0; i < 500; i++) {
      const double lon = 180.0 * uniform(rng);
      const double lat = std::asin(uniform(rng)) * 180.0 / PI;
      const auto point = grid.location(lon, lat);

      DgLocation direct(*point);
      dgg.planeRF().convert(&direct);
      const DgDVec2D expected = *dgg.planeRF().getAddress(direct);

      const std::vector<const DgRFBase*> frames =
                    { &dgg.projTriRF(), &dgg.vertexRF(), &dgg.q2ddRF() };
      for (const DgRFBase* frame : frames) {
         DgLocation via(*point);
         frame->convert(&via);
         check(angle(grid.position(*point), grid.position(via)) < tol, name,
               "the point " + str(lon) + "," + str(lat) + " moves by going through " +
               frame->name());
         dgg.planeRF().convert(&via);
         const DgDVec2D found = *dgg.planeRF().getAddress(via);
         check(std::hypot((double) (found.x() - expected.x()),
                          (double) (found.y() - expected.y())) < tol, name,
               "the plane coordinates of " + str(lon) + "," + str(lat) + " are " +
               str(expected) + ", but " + str(found) + " via " + frame->name());
      }
   }
}

////////////////////////////////////////////////////////////////////////////////
int main (void)
{
   using namespace dgg::topo;
   const std::vector<GridType> types = {
      { "3H",  Hexagon,  D6, 3, false },
      { "4H",  Hexagon,  D6, 4, false },
      { "7H",  Hexagon,  D6, 7, false },
      { "43H", Hexagon,  D6, 4, true  },
      { "4D",  Diamond,  D4, 4, false },
      { "4T",  Triangle, D3, 4, false }
   };

   for (const std::string proj : { "ISEA", "FULLER" }) {
      for (const GridType& type : types) {
         for (int res = 1; res <= 3; res++) {
            const std::string name = proj + type.name + " res " + str(res);
            const Grid grid(type, proj, res);
            const CellID nCells = grid.dgg().bndRF().size();
            check(nCells == grid.dgg().gridStats().nCells(), name,
                  "the grid statistics have the wrong number of cells");
            checkPoints(grid, name, nCells);
            checkConversions(grid, name);
            checkCorners(grid, name, nCells);
            checkIteration(grid, name, nCells);
            checkSpacing(grid, name, nCells, type.topology);
            checkTiling(grid, name, nCells, type.topology);
            if (type.topology == Hexagon && res < 3) checkHierarchy(grid, name, res);
         }
      }
   }

   for (const GridType& type : types) {
      const Grid grid(type, "ISEA", 34);
      for (int res = 1; res <= 35; res++)
         checkCellCount(grid, type.name + " res " + str(res), res);
   }

   std::cout << (failures ? str(failures) + " checks failed" : "all checks passed")
             << std::endl;
   return failures ? EXIT_FAILURE : EXIT_SUCCESS;

} // main
