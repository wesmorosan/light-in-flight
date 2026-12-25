#pragma once
// A second renderer that shares only the scene code with the first one: plain volumetric path tracing from
// the camera with explicit connections to a point or spot light, and no density estimation. It cannot see
// light through glass or in mirrors, but where it works it has no blur at all, which makes it a good judge.
#include "tracer.h"
void renderReference(const Scene& scene, Film& film, int samples, uint64_t seed, bool cameraTime, double um);
