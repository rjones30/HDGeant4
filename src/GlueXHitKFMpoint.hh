//
// GlueXHitKFMpoint - class header
//
// author: richard.t.jones at uconn.edu
// version: december 10, 2026
//
// Truth points in the KLF flux monitor (KFM): one per track entering
// a straw layer (system 0) or a scintillator layer (system 1 = FWC,
// 2 = FRI, 3 = TOF), modelled on GlueXHitCDCpoint / GlueXHitFTOFpoint.
//
// In the context of the Geant4 event-level multithreading model,
// this class is "thread-local", ie. has thread-local state. Its
// allocator is designed to run within a worker thread context.
// This class is final, do NOT try to derive another class from it.

#ifndef GlueXHitKFMpoint_h
#define GlueXHitKFMpoint_h 1

#include "G4VHit.hh"
#include "G4THitsMap.hh"
#include "G4Allocator.hh"

class GlueXHitKFMpoint : public G4VHit
{
 public:
   GlueXHitKFMpoint() {}
   GlueXHitKFMpoint(const GlueXHitKFMpoint &src);
   int operator==(const GlueXHitKFMpoint &right) const;
   GlueXHitKFMpoint &operator+=(const GlueXHitKFMpoint &right);

   void *operator new(size_t);
   void operator delete(void *aHit);

   void Draw() const;
   void Print() const;

   // no reason to hide hit data

   G4int system_;        // 0 = straws, 1 = FWC, 2 = FRI, 3 = TOF
   G4int module_;        // tracker module (straws only, else 0)
   G4int layer_;         // layer within the module or system
   G4double E_GeV;       // total energy (GeV) of this track at this point
   G4double dEdx_GeV_cm; // energy loss rate (GeV/cm) in the straw (straws only)
   G4double dradius_cm;  // distance of track from the wire (straws only)
   G4bool primary_;      // true if track belongs to from a primary particle
   G4int ptype_G3;       // G3 type of particle making this track
   G4double px_GeV;      // momentum (GeV/c) of track at point, x component
   G4double py_GeV;      // momentum (GeV/c) of track at point, y component
   G4double pz_GeV;      // momentum (GeV/c) of track at point, z component
   G4double x_cm;        // global x coordinate of track at point (cm)
   G4double y_cm;        // global y coordinate of track at point (cm)
   G4double z_cm;        // global z coordinate of track at point (cm)
   G4double t_ns;        // time of track crossing at point (ns)
   G4int track_;         // Geant4 track ID of particle making this track
   G4int trackID_;       // GlueX-assigned track ID of particle making this track

   G4int GetKey() const { return (track_ << 20) + int(t_ns * 100); }
};

typedef G4THitsMap<GlueXHitKFMpoint> GlueXHitsMapKFMpoint;

extern G4ThreadLocal G4Allocator<GlueXHitKFMpoint>* GlueXHitKFMpointAllocator;

inline void* GlueXHitKFMpoint::operator new(size_t)
{
   if (!GlueXHitKFMpointAllocator)
      GlueXHitKFMpointAllocator = new G4Allocator<GlueXHitKFMpoint>;
   return (void *) GlueXHitKFMpointAllocator->MallocSingle();
}

inline void GlueXHitKFMpoint::operator delete(void *aHit)
{
   GlueXHitKFMpointAllocator->FreeSingle((GlueXHitKFMpoint*) aHit);
}

#endif
