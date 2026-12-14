/*
 * ConfinedHardSpheresStepsApp.java
 *
 * A test version of ConfinedHardSpheresStabilityApp, used to choose the
 * Lindemann threshold. It runs the same Monte Carlo simulation of hard
 * spheres between two flat hard walls separated by H (stored as Lx), in
 * units of the sphere diameter, with y and z periodic.
 *
 * Besides the usual Lindemann ratio at the end of each run, it records
 * the Lindemann ratio at every snapshot, so L can be plotted against the
 * number of MC steps. In a fluid, L keeps growing with the number of
 * steps; in a solid, it levels off. The lowest packing fraction where L
 * levels off marks freezing, without choosing a threshold in advance.
 *
 * Authors: Oreoluwa Alade and Alan Denton
 */

package org.opensourcephysics.sip.Hertz;

import java.io.File;
import java.awt.Color;
import java.io.FileWriter;
import java.io.IOException;
import java.io.BufferedWriter;
import java.text.DecimalFormat;
import org.opensourcephysics.frames.Display3DFrame;
import org.opensourcephysics.controls.AbstractSimulation;
import org.opensourcephysics.controls.SimulationControl;
import org.opensourcephysics.display3d.simple3d.ElementSphere;
import org.opensourcephysics.display3d.simple3d.ElementBox;

public class ConfinedHardSpheresStepsApp extends AbstractSimulation {
	ConfinedHardSpheresSteps particles = new ConfinedHardSpheresSteps();
	// Counts sampled particle-centre positions between the two walls
	double[] positionDist;
	boolean firstDensityRun = true;
	StringBuilder lindemannOutput;
	StringBuilder densityOutput;
	StringBuilder ratioOutput;
	StringBuilder stepsOutput;

	Display3DFrame display3d = new Display3DFrame("Simulation animation");

	ElementSphere[] nanoSphere;
	ElementBox rightWall;
	boolean added = false;

	double etaStart, etaMax, eta; // packing fraction scan
	boolean incrementEta = true;
	boolean scanComplete = false;

	DecimalFormat decimalFormat = new DecimalFormat("#.#######");

	/**
	 * Initializes the model.
	 */
	public void initialize() {

		scanComplete = false;
		added = false;

		etaStart = control.getDouble("Packing fraction start");
		etaMax = control.getDouble("Packing fraction max");
		particles.deta = control.getDouble("Packing fraction increment");
		particles.N = control.getInt("N"); // number of particles
		String configuration = control.getString("Initial configuration");
		particles.initConfig = configuration;

		particles.nLayers = control.getInt("Layers"); // number of layers between the walls

		particles.layerSymmetry = control.getString("Layer symmetry"); // "triangular" or "square"

		if (configuration.toUpperCase().equals("LAYERED")) {
			if (particles.layerSymmetry.equalsIgnoreCase("triangular")) {
				particles.nCols = 7; // particles in each row
				particles.nRows = 8; // rows sqrt(3)/2 apart; the box is made slightly shorter in z to fit them
										// exactly
			} else {
				particles.nCols = 8; // equal rows and columns, so a square layer fits the square box
				particles.nRows = 8;
			}
			particles.N = particles.nLayers * particles.nCols * particles.nRows; // 56 per triangular layer, 64 per
																					// square layer
		}

		particles.tolerance = control.getDouble("Displacement tolerance");
		particles.delay = control.getDouble("Delay");
		particles.snapshotInterval = control.getInt("Snapshot interval");
		particles.stop = control.getInt("Stop");
		particles.fileExtension = control.getString("File extension");
		particles.Lx = control.getDouble("Wall separation H"); // in sphere diameters
		if (incrementEta) {
			eta = etaStart;
			incrementEta = false;
		}
		particles.eta = eta;

		particles.initialize(configuration);
		control.println("H = " + decimalFormat.format(particles.Lx) + ", N = " + particles.N
				+ ", eta = " + decimalFormat.format(eta)
				+ ", side = " + decimalFormat.format(particles.side)
				+ ", sideZ = " + decimalFormat.format(particles.sideZ)
				+ (particles.startOverlaps ? ", starting lattice overlaps: skipped" : ""));
		positionDist = new double[100]; // Start a new position count for this run; all 100 entries begin at zero

		if (display3d != null)
			display3d.dispose(); // closes old simulation frame if present
		display3d = new Display3DFrame("Simulation animation");
		display3d.setPreferredMinMax(0, particles.Lx, 0, particles.side, 0, particles.sideZ);
		display3d.setSquareAspect(true);

		if (!particles.bulk) {
			double wallThickness = 0.02;

			// Left wall at x = 0
			ElementBox leftWall = new ElementBox();
			leftWall.setSizeXYZ(wallThickness, particles.side, particles.sideZ);
			leftWall.setXYZ(0.0, particles.side / 2.0, particles.sideZ / 2.0);
			leftWall.getStyle().setFillColor(new Color(0, 0, 0, 30));
			leftWall.getStyle().setLineColor(Color.BLACK);
			display3d.addElement(leftWall);

			// Right wall at x = Lx
			rightWall = new ElementBox();
			rightWall.setSizeXYZ(wallThickness, particles.side, particles.sideZ);
			rightWall.setXYZ(particles.Lx, particles.side / 2.0, particles.sideZ / 2.0);
			rightWall.getStyle().setFillColor(new Color(0, 0, 0, 30));
			rightWall.getStyle().setLineColor(Color.BLACK);
			display3d.addElement(rightWall);
		}

		// add simple3d.Element particles to the arrays
		if (!added) { // particles can be added only once
			nanoSphere = new ElementSphere[particles.N];

			for (int i = 0; i < particles.N; i++) {
				nanoSphere[i] = new ElementSphere();
				display3d.addElement(nanoSphere[i]);
			}
			added = true;
		}

		// initialize visualization elements for particles
		for (int i = 0; i < particles.N; i++) {
			nanoSphere[i].setSizeXYZ(1.0, 1.0, 1.0); // diameter 1
			nanoSphere[i].getStyle().setFillColor(new Color(220, 40, 40, 80));
			// Show y and z inside the periodic display box.
			double displayY = ((particles.y[i] % particles.side) + particles.side) % particles.side;
			double displayZ = ((particles.z[i] % particles.sideZ) + particles.sideZ) % particles.sideZ;

			nanoSphere[i].setXYZ(particles.x[i], displayY, displayZ);
		}
	}

	/**
	 * Does a simulation step.
	 */
	public void doStep() {
		if (scanComplete)
			return; // stop if scan is complete

		// A starting lattice that overlaps cannot be run: record it and move on.
		if (particles.startOverlaps) {
			writeData();
			nextPackingFraction();
			return;
		}

		particles.step();

		if (particles.steps <= particles.stop) {
			if (particles.steps > particles.delay) {
				if ((particles.steps - particles.delay) % particles.snapshotInterval == 0) { // decide when to take a
																								// snapshot

					// Count each particle's x position at this sampling time
					double dx = particles.Lx / positionDist.length;

					for (int i = 0; i < particles.N; i++) {
						double xi = ((particles.x[i] % particles.Lx) + particles.Lx) % particles.Lx; // wraps x in bulk;
																										// no change
																										// between walls
						int b = (int) (xi / dx);

						// Include a particle whose centre is exactly at the right edge
						if (b == positionDist.length)
							b--;

						positionDist[b]++; // Record one particle at this x position
					}
				}
			}
		}

		if (particles.steps == particles.stop) {
			writeData();

			System.out.println("State point finished: H=" + particles.Lx
					+ ", eta=" + eta
					+ ", samples=" + particles.numberOfConfigurations);

			nextPackingFraction();
			return;
		}

		display3d.setMessage("Number of steps: " + particles.steps); // update steps

		if (control.getBoolean("Visualization on")) { // visualization updates
			for (int i = 0; i < particles.N; i++) {
				double displayY = ((particles.y[i] % particles.side) + particles.side) % particles.side;
				double displayZ = ((particles.z[i] % particles.sideZ) + particles.sideZ) % particles.sideZ;

				nanoSphere[i].setXYZ(particles.x[i], displayY, displayZ);
			}
		}
	}

	/**
	 * Moves to the next packing fraction and rebuilds the lattice, or ends the
	 * scan.
	 */
	public void nextPackingFraction() {
		eta += particles.deta;

		if (eta > etaMax) {
			control.println("Scan finished at H = " + particles.Lx + ", files written");
			scanComplete = true;
			return;
		}

		control.println("Starting eta = " + decimalFormat.format(eta));
		initialize();
	}

	/**
	 * Resets the model to its default state.
	 */
	public void reset() {

		incrementEta = true;
		firstDensityRun = true;
		enableStepsPerDisplay(true);
		control.setValue("Packing fraction start", 0.46);
		control.setValue("Packing fraction max", 0.545);
		control.setValue("Packing fraction increment", 0.01);
		control.setValue("Initial configuration", "FCC"); // "LAYERED", or "FCC" for the bulk test
		control.setValue("Layers", 2); // number of layers between the walls (used when the start is LAYERED)
		control.setValue("Layer symmetry", "triangular"); // "triangular" or "square"
		control.setValue("N", 108); // used for FCC (32, 108, 256, 500); with LAYERED, N = layers x particles per
									// layer
		control.setValue("Wall separation H", 2.0); // in sphere diameters
		control.setValue("Displacement tolerance", 0.1); // in sphere diameters
		control.setValue("Delay", 0); // steps after which statistics collection starts
		control.setValue("Snapshot interval", 500); // steps separating successive samples
		control.setValue("Stop", 500000); // steps after which statistics collection stops
		control.setValue("File extension", "steps");
		control.setAdjustableValue("Visualization on", true);
	}

	public void stop() {
		control.println("Number of MC steps = " + particles.steps);
		control.println("Acceptance ratio = " + decimalFormat.format(particles.acceptanceRatio()));
	}

	public void writeData() {

		double M = particles.numberOfConfigurations;
		double lindemann = Double.NaN; // stays NaN for a skipped packing fraction

		if (!particles.startOverlaps) { // if there is no overlap in the initial configuration
			if (M == 0) {
				throw new IllegalStateException("No configurations were sampled.");
			}
			lindemann = Math.sqrt(particles.meanSquareDisplacement()) / particles.nnDistance; // in-plane between walls,
																								// 3D in bulk
		}

		double dx = particles.Lx / positionDist.length;
		double meanDensity = particles.N
				/ (particles.Lx * particles.side * particles.sideZ);

		// Set up the three outputs when the first packing fraction finishes
		if (firstDensityRun) {
			lindemannOutput = new StringBuilder();
			densityOutput = new StringBuilder();
			ratioOutput = new StringBuilder();
			stepsOutput = new StringBuilder();

			String[] parameters = {
					"# Hard spheres; lengths in units of the sphere diameter",
					"# Wall separation H is listed in each data row (box side in bulk)",
					"# Ly and Lz change with eta; Lz = Ly for square layers, Lz = (8 sqrt(3)/2 / 7) Ly for triangular",
					"# Number of particles: " + particles.N,
					"# Initial configuration: " + particles.initConfig,
					"# Layers: " + particles.nLayers,
					"# Layer symmetry: " + particles.layerSymmetry,
					"# Packing fraction start: " + etaStart,
					"# Packing fraction max: " + etaMax,
					"# Packing fraction increment: " + particles.deta,
					"# MC steps: " + particles.stop,
					"# Equilibration steps: " + particles.delay,
					"# Snapshot interval: " + particles.snapshotInterval,
					"# Displacement tolerance: " + particles.tolerance,
					"# Position bins: " + positionDist.length,
					"# L = NaN marks a packing fraction where the starting lattice overlaps"
			};

			for (String parameter : parameters) {
				lindemannOutput.append(parameter).append('\n');
				densityOutput.append(parameter).append('\n');
				ratioOutput.append(parameter).append('\n');
				stepsOutput.append(parameter).append('\n');
			}

			lindemannOutput.append("\n# H, eta, L\n");
			densityOutput.append("\n# H, eta, x, n(x)\n");
			ratioOutput.append("\n# H, eta, x, n(x)/meanDensity\n");
			stepsOutput.append("\n# H, eta, steps, L\n");
			firstDensityRun = false;
		}

		// One row for this packing fraction
		lindemannOutput.append(particles.Lx).append(", ")
				.append(eta).append(", ")
				.append(lindemann).append('\n');

		control.println("H = " + decimalFormat.format(particles.Lx)
				+ ", eta = " + decimalFormat.format(eta)
				+ ", L = " + decimalFormat.format(lindemann));

		// Add this packing fraction's number-density profile and density ratio to
		// memory.
		if (!particles.startOverlaps) {
			for (int b = 0; b < positionDist.length; b++) {
				double x = (b + 0.5) * dx;

				double numberDensity = positionDist[b]
						/ (M * particles.side * particles.sideZ * dx);

				double densityRatio = numberDensity / meanDensity;

				densityOutput.append(particles.Lx).append(", ")
						.append(eta).append(", ")
						.append(x).append(", ")
						.append(numberDensity).append('\n');

				ratioOutput.append(particles.Lx).append(", ")
						.append(eta).append(", ")
						.append(x).append(", ")
						.append(densityRatio).append('\n');
			}
			stepsOutput.append(particles.lindemannSteps); // L at each snapshot for this packing fraction

		}

		// Keep results in memory until the final packing fraction finishes.
		if (eta + particles.deta <= etaMax) {
			return;
		}

		// The full scan is finished: create the folder and three files.
		try {
			File directory = new File(
					"data/confined/hardspheres_steps/N" + particles.N);

			if (!directory.exists() && !directory.mkdirs()) {
				throw new IOException("Could not create " + directory);
			}

			String scanName = "N" + particles.N
					+ "_" + particles.initConfig
					+ "_H" + decimalFormat.format(particles.Lx)
					+ "_eta" + etaStart
					+ "_to_" + decimalFormat.format(eta)
					+ "_deta" + particles.deta
					+ "_run" + particles.fileExtension + ".txt";

			File lindemannFile = new File(directory,
					"lindemann_" + scanName);
			File densityFile = new File(directory,
					"number_density_" + scanName);
			File ratioFile = new File(directory,
					"density_ratio_" + scanName);
			File stepsFile = new File(directory,
					"lindemann_steps_" + scanName);

			// Protect files from an earlier scan.
			if (lindemannFile.exists()
					|| densityFile.exists()
					|| ratioFile.exists()
					|| stepsFile.exists()) {
				throw new IllegalStateException(
						"Scan files already exist in " + directory
								+ ". Choose a new file extension before running.");
			}

			try (BufferedWriter lindemannWriter = new BufferedWriter(new FileWriter(lindemannFile));
					BufferedWriter densityWriter = new BufferedWriter(new FileWriter(densityFile));
					BufferedWriter ratioWriter = new BufferedWriter(new FileWriter(ratioFile));
					BufferedWriter stepsWriter = new BufferedWriter(new FileWriter(stepsFile))) {

				lindemannWriter.write(lindemannOutput.toString());
				densityWriter.write(densityOutput.toString());
				ratioWriter.write(ratioOutput.toString());
				stepsWriter.write(stepsOutput.toString());
			}

		} catch (IOException e) {
			throw new RuntimeException(
					"Could not write stability data.", e);
		}
	}

	/**
	 * Start the Java application.
	 *
	 * @param args
	 *             command line parameters
	 */
	public static void main(String[] args) { // set up animation control
		@SuppressWarnings("unused")
		SimulationControl control = SimulationControl.createApp(new ConfinedHardSpheresStepsApp());
	}
}