//
// GlueXHitKFMstraw - class header
//
// author: richard.t.jones at uconn.edu
// version: december 10, 2026
//
// Straw hits in the tracker of the KLF flux monitor (KFM), modelled
// on GlueXHitCDCstraw. A straw is identified by module (1-4), layer
// (1-4), straw (index across the layer) and piece (0 = whole straw,
// 1 / 2 = the local +y / -y piece of a straw split by the beam hole).
//
// In the context of the Geant4 event-level multithreading model,
// this class is "thread-local", ie. has thread-local state. Its
// allocator is designed to run within a worker thread context.
// This class is final, do NOT try to derive another class from it.

#ifndef GlueXHitKFMstraw_h
#define GlueXHitKFMstraw_h 1

#include "G4VHit.hh"
#include "G4THitsMap.hh"
#include "G4Allocator.hh"
#include "G4ThreeVector.hh"

class GlueXHitKFMstraw : public G4VHit
{
 public:
   GlueXHitKFMstraw() {}
   GlueXHitKFMstraw(G4int module, G4int layer, G4int straw, G4int piece);
   GlueXHitKFMstraw(const GlueXHitKFMstraw &src);
   int operator==(const GlueXHitKFMstraw &right) const;
   GlueXHitKFMstraw &operator+=(const GlueXHitKFMstraw &right);

   void *operator new(size_t);
   void operator delete(void *aHit);

   void Draw() const;
   void Print() const;

   // no reason to hide hit data

   G4int module_;          // tracker module, 1-4 from upstream
   G4int layer_;           // straw layer within the module, 1-4 from upstream
   G4int straw_;           // straw index across the layer, from 1 at local -x
   G4int piece_;           // 0 = whole straw, 1 / 2 = local +y / -y piece

   struct hitinfo_t {
      G4double track_;     // G4 track number making this hit
      G4double q_fC;       // pulse integral (fC)
      G4double t_ns;       // pulse leading-edge time (ns)
      G4double d_cm;       // distance (cm) of closest cluster to the wire
      G4double itrack_;    // track index of first particle making this hit
      G4double ptype_G3;   // G3 type of first particle making this hit
      G4double t0_ns;      // time at start of track segment
      G4double t1_ns;      // time at end of track segment
      G4ThreeVector x0_g;  // global coordinates of start of track segment
      G4ThreeVector x1_g;  // global coordinates of end of track segment
   };
   std::vector<hitinfo_t> hits;

   G4int GetKey() const { return GetKey(module_, layer_, straw_, piece_); }
   static G4int GetKey(G4int module, G4int layer, G4int straw, G4int piece) {
      return (module << 24) + (layer << 16) + (straw << 4) + piece;
   }
};

typedef G4THitsMap<GlueXHitKFMstraw> GlueXHitsMapKFMstraw;

extern G4ThreadLocal G4Allocator<GlueXHitKFMstraw>* GlueXHitKFMstrawAllocator;

inline void* GlueXHitKFMstraw::operator new(size_t)
{
   if (!GlueXHitKFMstrawAllocator)
      GlueXHitKFMstrawAllocator = new G4Allocator<GlueXHitKFMstraw>;
   return (void *) GlueXHitKFMstrawAllocator->MallocSingle();
}

inline void GlueXHitKFMstraw::operator delete(void *aHit)
{
   GlueXHitKFMstrawAllocator->FreeSingle((GlueXHitKFMstraw*) aHit);
}

#endif
