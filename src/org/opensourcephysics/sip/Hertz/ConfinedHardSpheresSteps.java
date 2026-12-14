/*
 * ConfinedHardSpheresSteps.java
 *
 * A test version of ConfinedHardSpheresStability, used to choose the
 * Lindemann threshold. Monte Carlo simulation of hard spheres between
 * two flat hard walls at x = 0 and x = Lx, or in a bulk periodic box.
 * Lengths are in units of the sphere diameter, so sigma = 1.
 *
 * The particles start from flat triangular or square layers parallel
 * to the walls, or from an FCC lattice for the bulk test. A trial move
 * is accepted only if the moved sphere overlaps no other sphere and,
 * between walls, its centre stays at least 1/2 from each wall.
 *
 * The mean squared displacement of particles from their starting sites
 * is measured in y and z between walls (in-plane Lindemann ratio) and
 * in x, y and z in bulk. Besides the average over the run, the Lindemann
 * ratio is recorded at every snapshot, so it can be plotted against the
 * number of MC steps.
 *
 * Authors: Oreoluwa Alade and Alan Denton
 */

package org.opensourcephysics.sip.Hertz;

import java.util.Random;
import org.opensourcephysics.numerics.PBC;

public class ConfinedHardSpheresSteps {
   public int N; // number of particles
   public String initConfig; // initial configuration of particles
   public boolean bulk; // true for the FCC bulk test: no walls, periodic in x, y and z
   public double x[], y[], z[]; // particle coordinates
   public double x0[], y0[], z0[]; // starting positions
   public double eta, deta; // packing fraction and its increment
   public double Lx, side, sideZ, totalVol; // wall separation, box lengths in y and z, box volume
   public int nLayers, nRows, nCols; // number of layers, rows, and columns in the starting layers
   public String layerSymmetry; // pattern in each layer: "triangular" or "square"
   public double nnDistance, d; // nearest-neighbour distance of the starting lattice
   public double tolerance; // maximum trial displacement
   public int steps; // number of Monte Carlo steps
   public double delay, stop; // steps after which statistics are collected and not collected
   public int snapshotInterval; // steps between samples
   public double numberOfConfigurations; // number of samples
   public double squaredDisplacementSum, squaredDisplacementAccumulator;
   public double dxOverN, dyOverN, dzOverN; // centre-of-mass drift
   public double accepted, attempted; // trial moves accepted and attempted
   public boolean startOverlaps; // true if the starting lattice has overlaps at this packing fraction
   public String fileExtension;
   public StringBuilder lindemannSteps = new StringBuilder(); // L at each snapshot: H, eta, steps, L
   public Random random = new Random(12345); // random number generator for Monte Carlo moves

   /**
    * Initialize the model.
    *
    * @param configuration
    * Initial lattice structure
    */
   public void initialize(String configuration) {
      x = new double[N];
      y = new double[N];
      z = new double[N];
      x0 = new double[N];
      y0 = new double[N];
      z0 = new double[N];

      steps = 0;
      numberOfConfigurations = 0;
      squaredDisplacementAccumulator = 0;
      dxOverN = 0;
      dyOverN = 0;
      dzOverN = 0;
      accepted = 0;
      attempted = 0;
      lindemannSteps.setLength(0); // clear the Lindemann steps output for a new run

      bulk = configuration.toUpperCase().equals("FCC");

      if (bulk) {
         side = Math.cbrt(Math.PI * N / (6.0 * eta)); // cubic box
         sideZ = side;
         Lx = side;
      } else {
         double aspect = 1.0; // sideZ / side; 1 for a square box
         if (layerSymmetry.equalsIgnoreCase("triangular")) {
            aspect = nRows * (Math.sqrt(3.0) / 2.0) / nCols; // rows sqrt(3)/2 apart fill the box height exactly
         }
         side = Math.sqrt(Math.PI * N / (6.0 * eta * Lx * aspect)); // box length in y
         sideZ = aspect * side; // box length in z
      }
      totalVol = Lx * side * sideZ;

      if (bulk) {
         setFCCpositions();
      } else {
         setLayeredPositions();
      }

      startOverlaps = hasOverlaps(); // immediately check for overlaps in the starting configuration
   }

   /**
    * Place particles in flat layers parallel to the walls,
    * with triangular or square order in each layer.
    */
   public void setLayeredPositions() {
      boolean triangular = layerSymmetry.equalsIgnoreCase("triangular");
      double dy = side / nCols; // distance between particles along a row
      double dz; // distance between rows
      if (triangular) {
         dz = Math.sqrt(3.0) / 2.0 * dy; // sqrt(3)/2 of dy, so the triangles are equilateral
      } else {
         dz = sideZ / nRows; // equal to dy, so the grid is square
      }
      nnDistance = dy;
      d = dy;

      int i = 0;
      for (int k = 0; k < nLayers; k++) {
         for (int iz = 0; iz < nRows; iz++) {
            for (int iy = 0; iy < nCols; iy++) {
               if (nLayers == 1) {
                  x[i] = Lx / 2.0; // a single layer sits in the middle
               } else {
                  x[i] = 0.5 + k * (Lx - 1.0) / (nLayers - 1);
                  if (x[i] > Lx - 0.5) x[i] = Lx - 0.5; // ensure layers stay within the box
               }

               if (triangular) {
                  y[i] = iy * dy + (iz % 2) * dy / 2. + (k % 2) * dy / 2.;
                  z[i] = iz * dz + (k % 2) * dz / 3.;
               } else {
                  y[i] = iy * dy + (k % 2) * dy / 2.;
                  z[i] = iz * dz + (k % 2) * dz / 2.;
               }

               x0[i] = x[i];
               y0[i] = y[i];
               z0[i] = z[i];
               i++;
            }
         }
      }
   }

   /**
    * Place particles on sites of an FCC lattice in a periodic cubic box.
    */
   public void setFCCpositions() {
      int ix, iy, iz, nx;
      double dnx = Math.cbrt(N/4.);
      d = side / dnx; // lattice constant
      nnDistance = d / Math.sqrt(2.0); // FCC nearest-neighbour distance
      nx = (int) dnx;
      if (dnx - nx > 0.00001) {
         nx++; // N/4 is not a perfect cube
      }

      int i = 0;
      for (ix = 0; ix < 2*nx; ix++) { // loop through particles in a row
         for (iy = 0; iy < 2*nx; iy++) { // loop through particles in a column
            for (iz = 0; iz < 2*nx; iz++) { // loop through particles in a layer
               if (i < N) { // check for remaining particles
                  if ((ix+iy+iz)%2 == 0) { // even sum: a corner or face-centre site
                     x[i] = ix * d/2.;
                     y[i] = iy * d/2.;
                     z[i] = iz * d/2.;

                     // starting positions
                     x0[i] = x[i];
                     y0[i] = y[i];
                     z0[i] = z[i];
                     i++;
                  }
               }
            }
         }
      }
   }

   /**
    * Returns true if sphere i overlaps another sphere or a wall.
    */
   public boolean overlaps(int i) {
      if (!bulk && (x[i] < 0.5 || x[i] > Lx - 0.5)) {
         return true; // centre closer than 1/2 to a wall
      }
      for (int j = 0; j < N; j++) {
         if (j != i) {
            double xij = bulk ? PBC.separation(x[i] - x[j], Lx) : x[i] - x[j];
            double yij = PBC.separation(y[i] - y[j], side);
            double zij = PBC.separation(z[i] - z[j], sideZ);
            if (xij * xij + yij * yij + zij * zij < 1.0) {
               return true; // centres closer than one diameter
            }
         }
      }
      return false;
   }

   /**
    * Returns true if any sphere in the starting lattice overlaps.
    */
   public boolean hasOverlaps() {
      for (int i = 0; i < N; i++) {
         if (overlaps(i)) {
            return true;
         }
      }
      return false;
   }

   /**
    * Do a Monte Carlo step: one trial move for each particle.
    */
   public void step() {
      steps++;

      for (int i = 0; i < N; i++) {
         double dxtrial = tolerance * 2. * (random.nextDouble() - 0.5);
         double dytrial = tolerance * 2. * (random.nextDouble() - 0.5);
         double dztrial = tolerance * 2. * (random.nextDouble() - 0.5);

         x[i] += dxtrial; // trial displacement
         y[i] += dytrial;
         z[i] += dztrial;
         attempted++;

         if (overlaps(i)) { // reject
            x[i] -= dxtrial;
            y[i] -= dytrial;
            z[i] -= dztrial;
         } else { // accept
            accepted++;
            dxOverN += dxtrial / N;
            dyOverN += dytrial / N;
            dzOverN += dztrial / N;
         }
      }

      if (steps > delay && (steps - delay) % snapshotInterval == 0) {
         calculateDisplacement();
      }
   }

   /**
    * Add this configuration's squared displacements to the running total.
    */
   public void calculateDisplacement() {
      squaredDisplacementSum = 0;
      for (int i = 0; i < N; i++) {
         double dxi = x[i] - x0[i] - dxOverN;
         double dyi = y[i] - y0[i] - dyOverN;
         double dzi = z[i] - z0[i] - dzOverN;
         if (bulk) {
            squaredDisplacementSum += dxi * dxi + dyi * dyi + dzi * dzi; // 3D in bulk
         } else {
            squaredDisplacementSum += dyi * dyi + dzi * dzi; // in-plane only, since the walls confine x
         }
      }
      double lindemannNow = Math.sqrt(squaredDisplacementSum / N) / nnDistance; // L at this snapshot
      lindemannSteps.append(Lx).append(", ").append(eta).append(", ")
            .append(steps).append(", ").append(lindemannNow).append('\n');
      squaredDisplacementAccumulator += squaredDisplacementSum;
      numberOfConfigurations++;
   }

   public double meanSquareDisplacement() {
      return squaredDisplacementAccumulator / N / numberOfConfigurations;
   }

   public double acceptanceRatio() {
      return accepted / attempted;
   }
}