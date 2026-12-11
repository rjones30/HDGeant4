//
// GlueXHitKFMcounter - class header
//
// author: richard.t.jones at uconn.edu
// version: december 10, 2026
//
// Scintillator hits in the KLF flux monitor (KFM), modelled on
// GlueXHitFTOFbar. One class serves the three scintillator systems:
//   system 1 = FWC (forward window counter): layer 1 conical / 2 flat,
//              element = wedge 1-24, one PMT on the outer edge (end 0);
//   system 2 = FRI (forward range indicator): layer 1-2, element = strip
//              1-26, end 0 / 1 = PMT at the local +y / -y end;
//   system 3 = TOF wall: layer 1, element = bar 1-22, end 0 / 1 = PMT
//              at the top / bottom end.
//
// In the context of the Geant4 event-level multithreading model,
// this class is "thread-local", ie. has thread-local state. Its
// allocator is designed to run within a worker thread context.
// This class is final, do NOT try to derive another class from it.

#ifndef GlueXHitKFMcounter_h
#define GlueXHitKFMcounter_h 1

#include "G4VHit.hh"
#include "G4THitsMap.hh"
#include "G4Allocator.hh"

class GlueXHitKFMcounter : public G4VHit
{
 public:
   GlueXHitKFMcounter() {}
   GlueXHitKFMcounter(G4int system, G4int layer, G4int element);
   GlueXHitKFMcounter(const GlueXHitKFMcounter &src);
   int operator==(const GlueXHitKFMcounter &right) const;
   GlueXHitKFMcounter &operator+=(const GlueXHitKFMcounter &right);

   void *operator new(size_t);
   void operator delete(void *aHit);

   void Draw() const;
   void Print() const;

   // no reason to hide hit data

   G4int system_;          // 1 = FWC, 2 = FRI, 3 = TOF
   G4int layer_;           // layer within the system (1 for the TOF)
   G4int element_;         // wedge, strip or bar number

   struct hitinfo_t {
      G4int end_;          // PMT: 0 = outer edge (FWC) or local +y end, 1 = -y end
      G4double dE_GeV;     // energy deposition seen at this PMT (GeV)
      G4double t_ns;       // pulse leading-edge time at this PMT (ns)
      G4int itrack_;       // track index of first particle making this hit
      G4int ptype_G3;      // G3 type of first particle making this hit
   };
   std::vector<hitinfo_t> hits;

   G4int GetKey() const { return GetKey(system_, layer_, element_); }
   static G4int GetKey(G4int system, G4int layer, G4int element) {
      return (system << 24) + (layer << 16) + element;
   }
};

typedef G4THitsMap<GlueXHitKFMcounter> GlueXHitsMapKFMcounter;

extern G4ThreadLocal G4Allocator<GlueXHitKFMcounter>* GlueXHitKFMcounterAllocator;

inline void* GlueXHitKFMcounter::operator new(size_t)
{
   if (!GlueXHitKFMcounterAllocator)
      GlueXHitKFMcounterAllocator = new G4Allocator<GlueXHitKFMcounter>;
   return (void *) GlueXHitKFMcounterAllocator->MallocSingle();
}

inline void GlueXHitKFMcounter::operator delete(void *aHit)
{
   GlueXHitKFMcounterAllocator->FreeSingle((GlueXHitKFMcounter*) aHit);
}

#endif
