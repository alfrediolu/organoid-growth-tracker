// ============================================================================
//  Organoid_Growth_Tracker_v2.ijm                  (ImageJ 1.53f+ / Fiji)
//
//  Longitudinal brightfield organoid analysis for timestamped TIFF stacks.
//
//  * Whole-field variance/texture segmentation (unchanged concept):
//      mask clock + scale bar -> Gaussian -> local variance -> sqrt -> 8-bit
//      -> Otsu dark -> close -> fill holes -> open -> (watershed) -> particles
//  * Actual elapsed time is read from each slice label ("used_71.9975h").
//    Times are NEVER invented: unreadable / TIME_REVIEW labels must be typed
//    in by the user after checking the clock montage.
//  * Persistent organoid IDs O1, O2, O3 ... (deterministic reading order on the
//    first analysed frame), one-to-one tracking using distance + area
//    continuity, limited track loss/reconnection, QC flags for ambiguous events.
//  * Per-organoid normalisation to its own area at treatment and separate
//    pre-/post-treatment log-linear growth rates vs actual elapsed time.
//
//  OUTPUT  <stack folder>/<stack name>_organoid_results/
//     *_summary.csv          one row per analysed acquisition (field level)
//     *_per_organoid.csv     one row per organoid per acquisition
//     *_track_rates.csv      pre/post rates + eligibility for each organoid
//     *_field_growth_rates.csv  pre/post rates for total field area (secondary)
//     *_tracking_QC.csv      every flagged observation + TRACK_LOST events
//     *_annotated.tif        RGB stack: outlines, O-labels, time, phase, flags
// ============================================================================

requires("1.53f");

// ------------------------------ global state --------------------------------
var origID = 0;
var pixW = 1;
var imgW = 0;
var imgH = 0;
var treatH = 72;

// burned-in clock / scale-bar regions (pixels)
var stampX = 0;
var stampY = 0;
var stampW = 0;
var stampH = 0;
var barX = 0;
var barY = 0;
var barW = 0;
var barH = 0;

// segmentation parameters (tunable in the preview loop)
var minArea = 3000;          // um^2
var varRadius = 4;           // px, Variance filter radius
var varianceMax = 60;        // display maximum used for the 8-bit conversion
var threshScale = 1.0;       // 1 = Otsu; <1 more sensitive; >1 stricter
var closeIterations = 6;     // number of binary Close iterations
var openIterations = 8;      // number of binary Open iterations
var useWatershed = true;
var excludeEdge = false;

// tracking parameters
var maxMove = 250;           // um, max centroid displacement between analysed frames
var areaMatchWeight = 0.5;   // weight of |ln(area ratio)| in the match score
var maxMissed = 2;           // analysed acquisitions an organoid may be missed
var ambigMargin = 0.25;      // score gap below which a match is called ambiguous
var jumpFrac = 0.6;          // LARGE_POSITION_JUMP if distance > jumpFrac*maxMove
var areaJumpFactor = 1.6;    // LARGE_AREA_JUMP if area ratio > factor or < 1/factor
var mergeAreaGain = 1.15;    // merged area must exceed largest contributor by this factor
var mergeCoverFrac = 0.8;    // merged area must be >= this fraction of summed areas
var mergeMinSecond = 0.2;    // 2nd contributor must be >= this fraction of the largest
var indepAreaLog = 0.5;      // |ln ratio| for an "independent" match that vetoes a merge
var splitParentMax = 0.85;   // parent area after split <= this * previous area
var splitChildMin = 0.15;    // child area >= this * previous parent area
var splitSumMin = 0.7;       // parent+child >= this * previous parent area
var splitSumMax = 1.6;       // parent+child <= this * previous parent area
var rowBandUm = 150;         // um, same "row" for initial O-numbering
var treatTol = 4;            // h, window around treatment for normalisation reference
var phaseTol = 0.5;          // h, |t - treatment| <= this is "At treatment"
var excludeFlaggedFromRates = true;

// per-frame detections (um)
var gN = 0;
var gArea = newArray(0);
var gX = newArray(0);
var gY = newArray(0);
var gBX = newArray(0);
var gBY = newArray(0);
var gBW = newArray(0);
var gBH = newArray(0);
var gEdge = newArray(0);
var gNAll = 0;
var gCountEdge = false;

// per-frame tracking output
var gTrack = newArray(0);    // 1-based organoid number; -1 = merged detection; 0 = none
var gQC = newArray(0);       // QC flag string per detection ("" = OK)
var mgDet = newArray(0);     // merged detection index (parallel with mgTrk)
var mgTrk = newArray(0);     // 0-based track index involved in that merge
var gEvText = "";
var gSeq = 0;
var gFrameNo = 0;
var gTimeNow = 0;

// persistent track state (index = organoid number - 1)
var trkX = newArray(0);
var trkY = newArray(0);
var trkArea = newArray(0);
var trkLast = newArray(0);
var trkLost = newArray(0);
var pvX = newArray(0);
var pvY = newArray(0);
var pvA = newArray(0);

// observation records (parallel arrays)
var recF = newArray(0);
var recT = newArray(0);
var recTrack = newArray(0);
var recArea = newArray(0);
var recX = newArray(0);
var recY = newArray(0);
var recQC = newArray(0);

// TRACK_LOST events (parallel arrays)
var evF = newArray(0);
var evT = newArray(0);
var evTrack = newArray(0);
var evNote = newArray(0);

// linear-fit results
var fSlope = NaN;
var fR2 = NaN;
var fN = 0;

// ============================================================================
//  MAIN
// ============================================================================
if (nImages == 0) exit("Open the time-lapse stack first.");
origID = getImageID();
origTitle = getTitle();
if (bitDepth() != 8) exit("This macro expects an 8-bit stack (Image > Type > 8-bit).");
nF = nSlices;
if (nF < 2) exit("Need a stack with at least 2 slices.");
imgW = getWidth();
imgH = getHeight();

stampX = round(imgW * 0.77);
stampY = round(imgH * 0.012);
stampW = round(imgW * 0.21);
stampH = round(imgH * 0.078);
barX = round(imgW * 0.505);
barY = round(imgH * 0.945);
barW = imgW - barX;
barH = round(imgH * 0.04);

// ---- general settings -------------------------------------------------------
Dialog.create("Organoid Growth Tracker v2 - general settings");
Dialog.addMessage("Stack: " + origTitle + "   (" + nF + " slices)");
Dialog.addNumber("Treatment added at (h):", 72);
Dialog.addNumber("Analyse every (h)   [0 = ALL slices]:", 0);
Dialog.addNumber("Tolerance around each requested interval (h)   [only if interval > 0]:", 2);
Dialog.addNumber("Normalisation window around treatment (+/- h):", treatTol);
Dialog.addNumber("Scale bar length (um):", 1000);
Dialog.addNumber("Scale bar length in pixels   [0 = auto-detect]:", 0);
Dialog.addCheckbox("Exclude POSSIBLE_MERGE / POSSIBLE_SPLIT observations from rate fits and treatment reference", excludeFlaggedFromRates);
Dialog.show();
treatH = Dialog.getNumber();
stepH = Dialog.getNumber();
tolH = Dialog.getNumber();
treatTol = Dialog.getNumber();
barUm = Dialog.getNumber();
barPx = Dialog.getNumber();
excludeFlaggedFromRates = Dialog.getCheckbox();

// ---- spatial calibration (manual pixel length has priority) -------------------
if (barPx <= 0) barPx = detectScaleBarPx();
if (barPx <= 0) barPx = getNumber("Scale bar not found automatically. Enter its length in pixels:", 574);
selectImage(origID);
run("Set Scale...", "distance=" + barPx + " known=" + barUm + " pixel=1 unit=um");
getPixelSize(unitStr, pixW, pixH);
print("\\Clear");
print("Scale: " + barPx + " px = " + barUm + " um   ->   um_per_pixel = " + d2s(pixW, 5));

// ---- slice times from labels ("used_...h"); nothing is ever inferred ------------
tt = newArray(nF);
tFlag = newArray(nF);
tLab = newArray(nF);
for (i = 1; i <= nF; i++) {
	selectImage(origID);
	setSlice(i);
	lab = getInfo("slice.label");
	tLab[i - 1] = lab;
	v = parseLabelTime(lab);
	rev = 0;
	if (isNaN(v)) rev = 1;
	else if (v < 0) rev = 1;
	if (indexOf(toUpperCase(lab), "TIME_REVIEW") >= 0) rev = 1;
	tFlag[i - 1] = rev;
	if (rev == 1) tt[i - 1] = -1;
	else tt[i - 1] = v;
}

// ---- TimeCheck montage: clock crop + assigned time -----------------------------------
selectImage(origID);
run("Duplicate...", "title=TimeCheck duplicate");
tcID = getImageID();
makeRectangle(stampX, stampY, stampW, stampH);
run("Crop");
for (i = 1; i <= nF; i++) {
	setSlice(i);
	if (tFlag[i - 1] == 1) {
		txt = "F" + i + " *** TIME_REVIEW ***";
		setColor(255);
		setLineWidth(6);
		drawRect(0, 0, getWidth(), getHeight());
	} else {
		txt = "F" + i + "  ->  " + d2s(tt[i - 1], 2) + " h";
	}
	run("Set Label...", "label=[" + txt + "]");
}
mRows = floor((nF + 3) / 4);
run("Make Montage...", "columns=4 rows=" + mRows + " scale=0.7 font=14 label");
rename("Clock check (screen time vs assigned time)");
selectImage(tcID);
close();

revMsg = "";
for (i = 1; i <= nF; i++) {
	if (tFlag[i - 1] == 1) revMsg = revMsg + "   F" + i + ": slice label = '" + tLab[i - 1] + "'\n";
}
if (revMsg == "") msg = "All slice labels were read (used_...h). Check them against the clock montage.";
else msg = "TIME_REVIEW - these slices have unreadable/flagged labels; type the correct time from the clock:\n" + revMsg;

defT = Array.copy(tt);
timesOK = false;
while (!timesOK) {
	Dialog.create("Confirm actual elapsed time of every slice (h)");
	Dialog.addMessage(msg);
	for (i = 1; i <= nF; i++) {
		if (i > 1 && (i - 1) % 4 != 0) Dialog.addToSameRow();
		lbl = "F" + i;
		if (tFlag[i - 1] == 1) lbl = lbl + " REVIEW";
		Dialog.addNumber(lbl, defT[i - 1], 4, 8, "h");
	}
	Dialog.show();
	for (i = 1; i <= nF; i++) defT[i - 1] = Dialog.getNumber();
	problem = "";
	for (i = 1; i <= nF; i++) {
		if (isNaN(defT[i - 1])) {
			problem = problem + "Slice " + i + " has no valid time.\n";
		} else if (defT[i - 1] < 0) {
			problem = problem + "Slice " + i + " has no valid time (enter it from the clock).\n";
		} else if (i > 1) {
			if (defT[i - 1] <= defT[i - 2]) problem = problem + "Slice " + i + " is not later than slice " + (i - 1) + ".\n";
		}
	}
	if (problem == "") timesOK = true;
	else showMessage("Please correct the times", problem);
}
closeByTitleStart("Clock check");
tt = Array.copy(defT);
for (i = 1; i <= nF; i++) {
	if (tFlag[i - 1] == 1) print("Slice " + i + ": TIME_REVIEW (label '" + tLab[i - 1] + "') -> time set manually to " + d2s(tt[i - 1], 4) + " h");
}

// ---- choose analysed slices (actual times are never altered) ----------------------------
keep = newArray(nF);
nKeep = 0;
firstF = -1;
lastF = -1;
treatF = -1;
bestTD = 1e9;
for (i = 1; i <= nF; i++) {
	k = 1;
	if (stepH > 0) {
		tgt = round(tt[i - 1] / stepH) * stepH;
		if (abs(tt[i - 1] - tgt) > tolH) k = 0;
	}
	keep[i - 1] = k;
	if (k == 1) {
		nKeep++;
		if (firstF < 0) firstF = i;
		lastF = i;
		dTr = abs(tt[i - 1] - treatH);
		if (dTr < bestTD) {
			bestTD = dTr;
			treatF = i;
		}
	}
}
if (nKeep < 2) exit("Fewer than 2 slices selected for analysis.");
print("Analysing " + nKeep + " of " + nF + " slices.  Preview frames: first F" + firstF + ", treatment F" + treatF + ", last F" + lastF);

// ---- segmentation / tracking preview loop ---------------------------------------------------
run("Options...", "iterations=1 count=1 black");
roiManager("Associate", "false");
segOK = false;
while (!segOK) {
	askSegParams();
	showPreview(firstF, tt[firstF - 1], "FIRST");
	if (treatF != firstF && treatF != lastF) showPreview(treatF, tt[treatF - 1], "TREATMENT");
	if (lastF != firstF) showPreview(lastF, tt[lastF - 1], "LAST");
	Dialog.create("Check the outlines");
	Dialog.addMessage("Preview images show the first, treatment-closest and last analysed frames.\nAre organoids outlined correctly (edge handling, merged/split objects, debris)?");
	Dialog.addChoice("Outlines look good?", newArray("Yes - analyse all frames", "No - adjust settings"));
	Dialog.show();
	ch = Dialog.getChoice();
	closeByTitleStart("Preview");
	if (startsWith(ch, "Yes")) segOK = true;
}

// ---- main analysis -----------------------------------------------------------------------------
setBatchMode(true);
selectImage(origID);
run("Duplicate...", "title=Annotated duplicate");
run("RGB Color");
annID = getImageID();

sumF = newArray(nKeep);
sumT = newArray(nKeep);
sumN = newArray(nKeep);
sumTot = newArray(nKeep);

trkX = newArray(0);
trkY = newArray(0);
trkArea = newArray(0);
trkLast = newArray(0);
trkLost = newArray(0);
recF = newArray(0);
recT = newArray(0);
recTrack = newArray(0);
recArea = newArray(0);
recX = newArray(0);
recY = newArray(0);
recQC = newArray(0);
evF = newArray(0);
evT = newArray(0);
evTrack = newArray(0);
evNote = newArray(0);

seq = 0;
for (f = 1; f <= nF; f++) {
	if (keep[f - 1] == 0) continue;
	showProgress(seq / nKeep);
	showStatus("Organoid tracker: slice " + f + " / " + nF);
	t = tt[f - 1];
	gSeq = seq;
	gFrameNo = f;
	gTimeNow = t;

	detect(f);
	assignTracks();

	tot = 0;
	for (j = 0; j < gN; j++) {
		tot = tot + gArea[j];
		if (gTrack[j] > 0) pushRec(f, t, gTrack[j], gArea[j], gX[j], gY[j], gQC[j]);
	}
	for (p = 0; p < mgDet.length; p++) {
		jj = mgDet[p];
		pushRec(f, t, mgTrk[p] + 1, gArea[jj], gX[jj], gY[jj], gQC[jj]);
	}
	sumF[seq] = f;
	sumT[seq] = t;
	sumN[seq] = gN;
	sumTot[seq] = tot;

	// annotated QC frame
	selectImage(annID);
	setSlice(f);
	run("Select None");
	setForegroundColor(255, 0, 0);
	run("Line Width...", "line=3");
	if (gN > 0) roiManager("Draw");
	run("Select None");
	setFont("SansSerif", 26, "bold");
	for (j = 0; j < gN; j++) {
		lbl = labelFor(j);
		if (gQC[j] != "") {
			ab = abbrevQC(gQC[j]);
			lbl = lbl + " [" + ab + "]";
			drawShadowed(lbl, round(gX[j] / pixW) - 15, round(gY[j] / pixW) + 9, 255, 140, 0);
		} else {
			drawShadowed(lbl, round(gX[j] / pixW) - 15, round(gY[j] / pixW) + 9, 255, 255, 0);
		}
	}
	ph = phaseOf(t);
	setFont("SansSerif", 30, "bold");
	drawShadowed("t = " + d2s(t, 1) + " h | " + ph, 20, 42, 255, 255, 255);
	setFont("SansSerif", 22, "bold");
	drawShadowed("organoids: " + gN + " | field area: " + d2s(tot, 0) + " um2", 20, 74, 255, 255, 255);
	if (gEvText != "") drawShadowed(gEvText, 20, 104, 255, 140, 0);
	run("Set Label...", "label=[t=" + d2s(t, 1) + "h]");
	seq++;
}
roiManager("reset");
run("Options...", "iterations=1 count=1 black do=Nothing");
nRec = recF.length;
nTr = trkX.length;
print("Tracked " + nTr + " organoids; " + nRec + " observations.");

// ---- per-organoid reference (own area nearest treatment) ------------------------------------------
refA = newArray(nTr);
refT = newArray(nTr);
hasRef = newArray(nTr);
for (k = 0; k < nTr; k++) {
	bestD = 1e9;
	for (r = 0; r < nRec; r++) {
		if (recTrack[r] != k + 1) continue;
		isB = isBadQC(recQC[r]);
		if (isB == 1) continue;
		dd = abs(recT[r] - treatH);
		if (dd <= treatTol && dd < bestD) {
			bestD = dd;
			refA[k] = recArea[r];
			refT[k] = recT[r];
			hasRef[k] = 1;
		}
	}
}

// ---- output folder ---------------------------------------------------------------------------------
selectImage(origID);
dir = getDirectory("image");
if (dir == "") dir = getDirectory("Choose an output folder");
dot = lastIndexOf(origTitle, ".");
if (dot > 0) base = substring(origTitle, 0, dot);
else base = origTitle;
out = dir + base + "_organoid_results" + File.separator;
File.makeDirectory(out);

// ---- summary.csv (field level) ---------------------------------------------------------------------
csv = "Frame,Time_h,Hours_from_treatment,Phase,N_organoids,Total_area_um2,Mean_area_um2,um_per_pixel,Fold_vs_first_frame,Fold_vs_treatment_frame\n";
refSeq = 0;
bestS = 1e9;
for (s = 0; s < nKeep; s++) {
	dS = abs(sumT[s] - treatH);
	if (dS < bestS) {
		bestS = dS;
		refSeq = s;
	}
}
for (s = 0; s < nKeep; s++) {
	ph = phaseOf(sumT[s]);
	meanA = NaN;
	if (sumN[s] > 0) meanA = sumTot[s] / sumN[s];
	fold0 = NaN;
	if (sumTot[0] > 0) fold0 = sumTot[s] / sumTot[0];
	foldT = NaN;
	if (sumTot[refSeq] > 0) foldT = sumTot[s] / sumTot[refSeq];
	c1 = num(sumT[s], 4);
	c2 = num(sumT[s] - treatH, 4);
	c3 = num(sumTot[s], 1);
	c4 = num(meanA, 1);
	c5 = num(pixW, 5);
	c6 = num(fold0, 4);
	c7 = num(foldT, 4);
	csv = csv + sumF[s] + "," + c1 + "," + c2 + "," + ph + "," + sumN[s] + "," + c3 + "," + c4 + "," + c5 + "," + c6 + "," + c7 + "\n";
}
File.saveString(csv, out + base + "_summary.csv");

// ---- per_organoid.csv -------------------------------------------------------------------------------
csv = "Organoid_ID,Frame,Time_h,Hours_from_treatment,Phase,Area_um2,X_um,Y_um,Normalized_area_pct,QC_flag\n";
for (k = 0; k < nTr; k++) {
	for (r = 0; r < nRec; r++) {
		if (recTrack[r] != k + 1) continue;
		ph = phaseOf(recT[r]);
		qc = recQC[r];
		normV = NaN;
		if (hasRef[k] == 1) normV = 100 * recArea[r] / refA[k];
		else qc = addFlag(qc, "NO_TREATMENT_REFERENCE");
		if (qc == "") qc = "OK";
		c1 = num(recT[r], 4);
		c2 = num(recT[r] - treatH, 4);
		c3 = num(recArea[r], 1);
		c4 = num(recX[r], 1);
		c5 = num(recY[r], 1);
		c6 = num(normV, 2);
		csv = csv + "O" + (k + 1) + "," + recF[r] + "," + c1 + "," + c2 + "," + ph + "," + c3 + "," + c4 + "," + c5 + "," + c6 + "," + qc + "\n";
	}
}
File.saveString(csv, out + base + "_per_organoid.csv");

// ---- track_rates.csv ---------------------------------------------------------------------------------
csv = "Organoid_ID,Pre_N_points,Pre_rate_per_h,Pre_percent_per_24h,Pre_R2,Post_N_points,Post_rate_per_h,Post_percent_per_24h,Post_R2,Rate_analysis_eligible,Ineligible_reason,N_observations,N_excluded_flagged,First_time_h,Last_time_h,Treatment_ref_time_h,Treatment_ref_area_um2\n";
for (k = 0; k < nTr; k++) {
	xPre = newArray(0);
	yPre = newArray(0);
	xPost = newArray(0);
	yPost = newArray(0);
	nObs = 0;
	nExcl = 0;
	nPreStrict = 0;
	nPostStrict = 0;
	firstT = NaN;
	lastT = NaN;
	for (r = 0; r < nRec; r++) {
		if (recTrack[r] != k + 1) continue;
		nObs++;
		if (isNaN(firstT)) firstT = recT[r];
		lastT = recT[r];
		isB = isBadQC(recQC[r]);
		if (isB == 1) {
			nExcl++;
			continue;
		}
		if (recT[r] < treatH - phaseTol) nPreStrict++;
		if (recT[r] > treatH + phaseTol) nPostStrict++;
		if (recT[r] <= treatH + phaseTol) {
			xPre = Array.concat(xPre, recT[r]);
			yPre = Array.concat(yPre, log(recArea[r]));
		}
		if (recT[r] >= treatH - phaseTol) {
			xPost = Array.concat(xPost, recT[r]);
			yPost = Array.concat(yPost, log(recArea[r]));
		}
	}
	reason = "";
	if (nPreStrict < 1) reason = reason + "no valid pre-treatment observation; ";
	if (hasRef[k] == 0) reason = reason + "no valid observation within +/-" + treatTol + " h of treatment; ";
	if (nPostStrict < 1) reason = reason + "no valid post-treatment observation; ";

	preN = xPre.length;
	preRate = NaN;
	prePct = NaN;
	preR2 = NaN;
	if (nPreStrict >= 1 && preN >= 3) {
		linfit(xPre, yPre);
		preRate = fSlope;
		preR2 = fR2;
		prePct = (exp(fSlope * 24) - 1) * 100;
	} else if (preN < 3) {
		reason = reason + "fewer than 3 pre-treatment points; ";
	}
	postN = xPost.length;
	postRate = NaN;
	postPct = NaN;
	postR2 = NaN;
	if (nPostStrict >= 1 && postN >= 3) {
		linfit(xPost, yPost);
		postRate = fSlope;
		postR2 = fR2;
		postPct = (exp(fSlope * 24) - 1) * 100;
	} else if (postN < 3) {
		reason = reason + "fewer than 3 post-treatment points; ";
	}
	elig = "YES";
	if (reason != "") elig = "NO";
	if (reason == "") reason = "-";
	c1 = num(preRate, 6);
	c2 = num(prePct, 2);
	c3 = num(preR2, 4);
	c4 = num(postRate, 6);
	c5 = num(postPct, 2);
	c6 = num(postR2, 4);
	c7 = num(firstT, 4);
	c8 = num(lastT, 4);
	c9 = NaN;
	c10 = NaN;
	if (hasRef[k] == 1) {
		c9 = refT[k];
		c10 = refA[k];
	}
	c9s = num(c9, 4);
	c10s = num(c10, 1);
	csv = csv + "O" + (k + 1) + "," + preN + "," + c1 + "," + c2 + "," + c3 + "," + postN + "," + c4 + "," + c5 + "," + c6 + "," + elig + "," + reason + "," + nObs + "," + nExcl + "," + c7 + "," + c8 + "," + c9s + "," + c10s + "\n";
	print("O" + (k + 1) + ": eligible=" + elig + " | pre " + c2 + " %/24h (n=" + preN + ") | post " + c5 + " %/24h (n=" + postN + ")");
}
File.saveString(csv, out + base + "_track_rates.csv");

// ---- field_growth_rates.csv (secondary, total field area) ---------------------------------------------
csv = "Segment,N_points,Specific_growth_rate_per_h,Percent_change_per_24h,Doubling_time_h,R2\n";
for (sg = 0; sg < 2; sg++) {
	xs = newArray(0);
	ys = newArray(0);
	for (s = 0; s < nKeep; s++) {
		inSeg = false;
		if (sg == 0 && sumT[s] <= treatH + phaseTol) inSeg = true;
		if (sg == 1 && sumT[s] >= treatH - phaseTol) inSeg = true;
		if (inSeg && sumTot[s] > 0) {
			xs = Array.concat(xs, sumT[s]);
			ys = Array.concat(ys, log(sumTot[s]));
		}
	}
	linfit(xs, ys);
	if (sg == 0) segName = "Pre-treatment";
	else segName = "Post-treatment";
	pct = NaN;
	dbl = NaN;
	if (!isNaN(fSlope)) pct = (exp(fSlope * 24) - 1) * 100;
	if (!isNaN(fSlope)) {
		if (fSlope > 0) dbl = log(2) / fSlope;
	}
	c1 = num(fSlope, 6);
	c2 = num(pct, 2);
	c3 = num(dbl, 1);
	c4 = num(fR2, 4);
	csv = csv + segName + "," + fN + "," + c1 + "," + c2 + "," + c3 + "," + c4 + "\n";
}
File.saveString(csv, out + base + "_field_growth_rates.csv");

// ---- tracking_QC.csv -------------------------------------------------------------------------------------
csv = "Frame,Time_h,Organoid_ID,QC_flag,Area_um2,X_um,Y_um,Note\n";
for (r = 0; r < nRec; r++) {
	if (recQC[r] == "") continue;
	c1 = num(recT[r], 4);
	c2 = num(recArea[r], 1);
	c3 = num(recX[r], 1);
	c4 = num(recY[r], 1);
	csv = csv + recF[r] + "," + c1 + ",O" + recTrack[r] + "," + recQC[r] + "," + c2 + "," + c3 + "," + c4 + ",review visually in annotated stack\n";
}
for (e = 0; e < evF.length; e++) {
	c1 = num(evT[e], 4);
	csv = csv + evF[e] + "," + c1 + ",O" + evTrack[e] + ",TRACK_LOST,NA,NA,NA," + evNote[e] + "\n";
}
File.saveString(csv, out + base + "_tracking_QC.csv");

// ---- annotated stack ---------------------------------------------------------------------------------------
selectImage(annID);
rename(base + "_annotated");
saveAs("Tiff", out + base + "_annotated.tif");
setBatchMode("exit and display");

print("Done. Results saved to: " + out);
print("Primary result: *_per_organoid.csv and *_track_rates.csv. Inspect *_annotated.tif for track switching before using them.");
showMessage("Organoid Growth Tracker v2", "Finished.\n" + nTr + " organoids tracked over " + nKeep + " acquisitions.\nSaved to:\n" + out + "\n\nCheck the annotated stack (O-labels) and tracking_QC.csv before using the rates.");

// ============================================================================
//  FUNCTIONS
// ============================================================================

// ---------------------------------------------------------------- detection
// Segment organoids in slice f of the original stack. Fills g* arrays (um) and the ROI Manager.
function detect(f) {
	selectImage(origID);
	setSlice(f);
	run("Duplicate...", "title=work_tmp");
	wID = getImageID();
	run("Select None");

	// most common grey level = background; paint burned-in clock and scale bar with it
	getStatistics(sArea, sMean, sMin, sMax, sSD, hist);
	bg = 0;
	bm = 0;
	for (i = 0; i < 256; i++) {
		if (hist[i] > bm) {
			bm = hist[i];
			bg = i;
		}
	}
	makeRectangle(stampX, stampY, stampW, stampH);
	changeValues(200, 255, bg);
	makeRectangle(barX, barY, barW, barH);
	changeValues(200, 255, bg);
	run("Select None");

	// local texture image: organoids textured (bright), background flat (dark)
	run("Gaussian Blur...", "sigma=1");
	run("32-bit");
	run("Variance...", "radius=" + varRadius);
	run("Square Root");
	setMinAndMax(0, varianceMax);
	run("8-bit");
	setAutoThreshold("Otsu dark");
	getThreshold(lo, hi);
	setThreshold(lo * threshScale, 255);
	run("Convert to Mask");

	// binary clean-up (Close/Open counts are ImageJ iterations, not radii)
	run("Options...", "iterations=" + closeIterations + " count=1 black pad do=Close");
	run("Fill Holes");
	run("Options...", "iterations=" + openIterations + " count=1 black pad do=Open");
	if (useWatershed) run("Watershed");
	run("Options...", "iterations=1 count=1 black");

	run("Set Measurements...", "area centroid bounding redirect=None decimal=3");
	if (gCountEdge && excludeEdge) {
		run("Clear Results");
		run("Analyze Particles...", "size=" + minArea + "-Infinity show=Nothing display clear");
		gNAll = nResults;
	}
	roiManager("reset");
	run("Clear Results");
	opt = "size=" + minArea + "-Infinity show=Nothing display clear add";
	if (excludeEdge) opt = opt + " exclude";
	run("Analyze Particles...", opt);

	gN = nResults;
	gArea = newArray(gN);
	gX = newArray(gN);
	gY = newArray(gN);
	gBX = newArray(gN);
	gBY = newArray(gN);
	gBW = newArray(gN);
	gBH = newArray(gN);
	gEdge = newArray(gN);
	eps = 0.5 * pixW;
	wUm = imgW * pixW;
	hUm = imgH * pixW;
	for (j = 0; j < gN; j++) {
		gArea[j] = getResult("Area", j);
		gX[j] = getResult("X", j);
		gY[j] = getResult("Y", j);
		gBX[j] = getResult("BX", j);
		gBY[j] = getResult("BY", j);
		gBW[j] = getResult("Width", j);
		gBH[j] = getResult("Height", j);
		gEdge[j] = 0;
		if (gBX[j] <= eps || gBY[j] <= eps || gBX[j] + gBW[j] >= wUm - eps || gBY[j] + gBH[j] >= hUm - eps) gEdge[j] = 1;
	}
	selectImage(wID);
	close();
}

// ----------------------------------------------------------------- tracking
function assignTracks() {
	gTrack = newArray(gN);
	gQC = newArray(gN);
	for (j = 0; j < gN; j++) gQC[j] = "";
	mgDet = newArray(0);
	mgTrk = newArray(0);
	gEvText = "";
	nOld = trkX.length;
	if (nOld == 0) {
		createInitialTracks();
	} else {
		matchTracks(nOld);
	}
	for (j = 0; j < gN; j++) {
		if (gEdge[j] == 1) {
			tmpQ = addFlag(gQC[j], "EDGE_OBJECT");
			gQC[j] = tmpQ;
		}
	}
}

// Deterministic O-numbering: top-to-bottom bands, left-to-right inside a band.
function readingOrder() {
	n = gN;
	byY = Array.rankPositions(gY);
	band = newArray(n);
	bandNo = 0;
	anchor = gY[byY[0]];
	for (i = 0; i < n; i++) {
		j = byY[i];
		if (gY[j] - anchor > rowBandUm) {
			bandNo++;
			anchor = gY[j];
		}
		band[j] = bandNo;
	}
	key = newArray(n);
	for (j = 0; j < n; j++) key[j] = band[j] * 1000000 + gX[j];
	rk = Array.rankPositions(key);
	return rk;
}

function createInitialTracks() {
	if (gN == 0) return;
	order = readingOrder();
	for (i = 0; i < gN; i++) {
		j = order[i];
		addTrack(j);
		gTrack[j] = trkX.length;
	}
}

function addTrack(j) {
	trkX = Array.concat(trkX, gX[j]);
	trkY = Array.concat(trkY, gY[j]);
	trkArea = Array.concat(trkArea, gArea[j]);
	trkLast = Array.concat(trkLast, gSeq);
	trkLost = Array.concat(trkLost, 0);
}

// Score of matching detection j to (previous state of) track k; 1e9 = not allowed.
function pairScore(j, k) {
	dx = gX[j] - pvX[k];
	dy = gY[j] - pvY[k];
	d = sqrt(dx * dx + dy * dy);
	if (d > maxMove) return 1e9;
	return d / maxMove + areaMatchWeight * abs(log(gArea[j] / pvA[k]));
}

function pairDist(j, k) {
	dx = gX[j] - pvX[k];
	dy = gY[j] - pvY[k];
	return sqrt(dx * dx + dy * dy);
}

// 1 if track k has a plausible detection other than jSkip (vetoes a merge call)
function hasIndependentMatch(k, jSkip) {
	for (j2 = 0; j2 < gN; j2++) {
		if (j2 == jSkip) continue;
		d = pairDist(j2, k);
		if (d <= maxMove) {
			if (abs(log(gArea[j2] / pvA[k])) <= indepAreaLog) return 1;
		}
	}
	return 0;
}

function addLostEvent(kid) {
	evF = Array.concat(evF, gFrameNo);
	evT = Array.concat(evT, gTimeNow);
	evTrack = Array.concat(evTrack, kid);
	evNote = Array.concat(evNote, "not matched for more than " + maxMissed + " analysed acquisitions");
	gEvText = gEvText + " TRACK_LOST:O" + kid;
}

function matchTracks(nOld) {
	pvX = Array.copy(trkX);
	pvY = Array.copy(trkY);
	pvA = Array.copy(trkArea);

	// 1) tracks unseen for too long are LOST (never reconnected afterwards)
	for (k = 0; k < nOld; k++) {
		if (trkLost[k] == 0) {
			if (gSeq - trkLast[k] > maxMissed + 1) {
				trkLost[k] = 1;
				addLostEvent(k + 1);
			}
		}
	}

	// 2) possible merges: >= 2 established organoids whose last positions lie inside one
	//    detection whose area is about their summed area -> do not guess which one it is
	claimed = newArray(nOld);
	for (j = 0; j < gN; j++) {
		m = 0.05 * maxOf(gBW[j], gBH[j]);
		cand = newArray(0);
		for (k = 0; k < nOld; k++) {
			if (trkLost[k] == 1) continue;
			if (claimed[k] == 1) continue;
			if (pvX[k] >= gBX[j] - m && pvX[k] <= gBX[j] + gBW[j] + m && pvY[k] >= gBY[j] - m && pvY[k] <= gBY[j] + gBH[j] + m) {
				ind = hasIndependentMatch(k, j);
				if (ind == 0) cand = Array.concat(cand, k);
			}
		}
		if (cand.length >= 2) {
			sumA = 0;
			maxA = 0;
			for (c = 0; c < cand.length; c++) {
				a = pvA[cand[c]];
				sumA = sumA + a;
				if (a > maxA) maxA = a;
			}
			if (gArea[j] >= mergeAreaGain * maxA && gArea[j] >= mergeCoverFrac * sumA && (sumA - maxA) >= mergeMinSecond * maxA) {
				gTrack[j] = -1;
				tmpQ = addFlag(gQC[j], "POSSIBLE_MERGE");
				gQC[j] = tmpQ;
				for (c = 0; c < cand.length; c++) {
					mgDet = Array.concat(mgDet, j);
					mgTrk = Array.concat(mgTrk, cand[c]);
					claimed[cand[c]] = 1;
				}
			}
		}
	}

	// 3) greedy one-to-one matching on position + area continuity
	matched = newArray(nOld);
	while (true) {
		best = 1e8;
		bj = -1;
		bk = -1;
		for (j = 0; j < gN; j++) {
			if (gTrack[j] != 0) continue;
			for (k = 0; k < nOld; k++) {
				if (trkLost[k] == 1) continue;
				if (claimed[k] == 1) continue;
				if (matched[k] == 1) continue;
				sc = pairScore(j, k);
				if (sc < best) {
					best = sc;
					bj = j;
					bk = k;
				}
			}
		}
		if (bj < 0) break;

		gTrack[bj] = bk + 1;
		matched[bk] = 1;
		fl = "";
		dd = pairDist(bj, bk);
		if (dd > jumpFrac * maxMove) fl = addFlag(fl, "LARGE_POSITION_JUMP");
		ratio = gArea[bj] / pvA[bk];
		if (ratio > areaJumpFactor || ratio < 1 / areaJumpFactor) fl = addFlag(fl, "LARGE_AREA_JUMP");
		if (gSeq - trkLast[bk] > 1) fl = addFlag(fl, "TRACK_RECONNECTED");
		alt = 1e9;
		for (k2 = 0; k2 < nOld; k2++) {
			if (k2 == bk) continue;
			if (trkLost[k2] == 1) continue;
			if (claimed[k2] == 1) continue;
			s2 = pairScore(bj, k2);
			if (s2 < alt) alt = s2;
		}
		for (j2 = 0; j2 < gN; j2++) {
			if (j2 == bj) continue;
			if (gTrack[j2] == -1) continue;
			s2 = pairScore(j2, bk);
			if (s2 < alt) alt = s2;
		}
		if (alt - best <= ambigMargin) fl = addFlag(fl, "MULTIPLE_PLAUSIBLE_MATCHES");
		gQC[bj] = fl;
		trkX[bk] = gX[bj];
		trkY[bk] = gY[bj];
		trkArea[bk] = gArea[bj];
		trkLast[bk] = gSeq;
	}

	// merged organoids are "held": present (not lost) but position/area not overwritten
	for (p = 0; p < mgTrk.length; p++) trkLast[mgTrk[p]] = gSeq;

	// 4) unmatched detections become new organoids with the next unused number
	for (j = 0; j < gN; j++) {
		if (gTrack[j] == 0) {
			addTrack(j);
			gTrack[j] = trkX.length;
			tmpQ = addFlag(gQC[j], "NEW_TRACK");
			gQC[j] = tmpQ;
		}
	}

	// 5) possible splits: a new object next to an established organoid that shrank while
	//    parent + fragment together are about the parent's previous area
	for (j2 = 0; j2 < gN; j2++) {
		if (gTrack[j2] <= nOld) continue;
		bestP = -1;
		bestD = 1e9;
		for (j = 0; j < gN; j++) {
			if (gTrack[j] < 1) continue;
			if (gTrack[j] > nOld) continue;
			k = gTrack[j] - 1;
			d = pairDist(j2, k);
			if (d > maxMove) continue;
			sumAr = gArea[j] + gArea[j2];
			if (gArea[j] <= splitParentMax * pvA[k] && gArea[j2] >= splitChildMin * pvA[k] && sumAr >= splitSumMin * pvA[k] && sumAr <= splitSumMax * pvA[k]) {
				if (d < bestD) {
					bestD = d;
					bestP = j;
				}
			}
		}
		if (bestP >= 0) {
			tmpQ = addFlag(gQC[bestP], "POSSIBLE_SPLIT");
			gQC[bestP] = tmpQ;
			tmpQ = addFlag(gQC[j2], "POSSIBLE_SPLIT");
			gQC[j2] = tmpQ;
		}
	}
}

function pushRec(f, t, id, area, x, y, qc) {
	recF = Array.concat(recF, f);
	recT = Array.concat(recT, t);
	recTrack = Array.concat(recTrack, id);
	recArea = Array.concat(recArea, area);
	recX = Array.concat(recX, x);
	recY = Array.concat(recY, y);
	recQC = Array.concat(recQC, qc);
}

// 1 if the observation is unreliable for fitting/normalising (merge or split)
function isBadQC(qc) {
	if (!excludeFlaggedFromRates) return 0;
	if (indexOf(qc, "POSSIBLE_MERGE") >= 0) return 1;
	if (indexOf(qc, "POSSIBLE_SPLIT") >= 0) return 1;
	return 0;
}

// ------------------------------------------------------------ preview / GUI
function askSegParams() {
	Dialog.create("Segmentation and tracking settings");
	Dialog.addNumber("Minimum organoid area (um^2):", minArea);
	Dialog.addNumber("Variance filter radius (px):", varRadius);
	Dialog.addNumber("Variance display maximum:", varianceMax);
	Dialog.addNumber("Threshold sensitivity (1 = Otsu, <1 more sensitive, >1 stricter):", threshScale);
	Dialog.addNumber("Closing iterations:", closeIterations);
	Dialog.addNumber("Opening iterations (more = removes more debris):", openIterations);
	Dialog.addCheckbox("Use watershed to separate touching organoids", useWatershed);
	Dialog.addCheckbox("Exclude organoids touching the image edge", excludeEdge);
	Dialog.addMessage("Tracking");
	Dialog.addNumber("Maximum centroid displacement between analyzed acquisitions (um):", maxMove);
	Dialog.addNumber("Area-continuity weight in match score:", areaMatchWeight);
	Dialog.addNumber("Analysed acquisitions an organoid may be missed before TRACK_LOST:", maxMissed);
	Dialog.show();
	minArea = Dialog.getNumber();
	varRadius = Dialog.getNumber();
	varianceMax = Dialog.getNumber();
	threshScale = Dialog.getNumber();
	closeIterations = Dialog.getNumber();
	openIterations = Dialog.getNumber();
	maxMove = Dialog.getNumber();
	areaMatchWeight = Dialog.getNumber();
	maxMissed = Dialog.getNumber();
	useWatershed = Dialog.getCheckbox();
	excludeEdge = Dialog.getCheckbox();
}

function showPreview(f, t, tag) {
	gCountEdge = true;
	detect(f);
	gCountEdge = false;
	selectImage(origID);
	setSlice(f);
	ttl = "Preview " + tag + " F" + f + " t=" + d2s(t, 1) + "h n=" + gN;
	run("Duplicate...", "title=[" + ttl + "]");
	run("RGB Color");
	run("Select None");
	setForegroundColor(255, 0, 0);
	run("Line Width...", "line=3");
	if (gN > 0) roiManager("Draw");
	run("Select None");
	ph = phaseOf(t);
	setFont("SansSerif", 28, "bold");
	drawShadowed(tag + ": t = " + d2s(t, 1) + " h | " + ph + " | organoids: " + gN, 20, 42, 255, 255, 255);
	setFont("SansSerif", 22, "bold");
	if (excludeEdge) {
		nEx = gNAll - gN;
		drawShadowed("Edge exclusion ON: " + nEx + " border-touching object(s) ignored", 20, 74, 255, 255, 0);
	} else {
		drawShadowed("Edge exclusion OFF: border-touching objects included (flag EDGE_OBJECT)", 20, 74, 255, 255, 0);
	}
}

function drawShadowed(txt, x, y, r, g, b) {
	setColor(0, 0, 0);
	drawString(txt, x + 2, y + 2);
	setColor(r, g, b);
	drawString(txt, x, y);
}

function labelFor(j) {
	if (gTrack[j] > 0) return "O" + gTrack[j];
	s = "";
	for (p = 0; p < mgDet.length; p++) {
		if (mgDet[p] == j) {
			if (s != "") s = s + "+";
			s = s + "O" + (mgTrk[p] + 1);
		}
	}
	return s;
}

function abbrevQC(q) {
	q = replace(q, "MULTIPLE_PLAUSIBLE_MATCHES", "AMBIG");
	q = replace(q, "TRACK_RECONNECTED", "RECON");
	q = replace(q, "LARGE_POSITION_JUMP", "POSJUMP");
	q = replace(q, "LARGE_AREA_JUMP", "AREAJUMP");
	q = replace(q, "POSSIBLE_MERGE", "MERGE?");
	q = replace(q, "POSSIBLE_SPLIT", "SPLIT?");
	q = replace(q, "EDGE_OBJECT", "EDGE");
	q = replace(q, "NEW_TRACK", "NEW");
	return q;
}

function closeByTitleStart(prefix) {
	for (i = nImages; i >= 1; i--) {
		selectImage(i);
		if (getImageID() != origID) {
			if (startsWith(getTitle(), prefix)) close();
		}
	}
	selectImage(origID);
}

// --------------------------------------------------------------- utilities
function addFlag(fl, name) {
	if (fl == "") return name;
	if (indexOf(fl, name) >= 0) return fl;
	return fl + ";" + name;
}

// "NA" for NaN, otherwise fixed decimals
function num(x, dec) {
	if (isNaN(x)) return "NA";
	return d2s(x, dec);
}

function phaseOf(t) {
	if (abs(t - treatH) <= phaseTol) return "At treatment";
	if (t < treatH) return "Pre-treatment";
	return "Post-treatment";
}

// hours from a slice label such as "t72h__used_71.9975h"; NaN if no used_ value
function parseLabelTime(lab) {
	k = indexOf(lab, "used_");
	if (k < 0) return NaN;
	s = substring(lab, k + 5);
	e = indexOf(s, "h");
	if (e > 0) s = substring(s, 0, e);
	return parseFloat(s);
}

// length (px) of the white burned-in scale bar near the bottom right; -1 if not found
function detectScaleBarPx() {
	selectImage(origID);
	setSlice(1);
	w = getWidth();
	h = getHeight();
	bestC = 0;
	bestY = -1;
	x0 = round(w * 0.45);
	for (y = round(h * 0.93); y < h; y++) {
		c = 0;
		for (x = x0; x < w; x++) {
			if (getPixel(x, y) >= 250) c++;
		}
		if (c > bestC) {
			bestC = c;
			bestY = y;
		}
	}
	if (bestC < 150) return -1;
	xa = -1;
	xb = -1;
	for (x = x0; x < w; x++) {
		if (getPixel(x, bestY) >= 250) {
			if (xa < 0) xa = x;
			xb = x;
		}
	}
	return xb - xa + 1;
}

// least-squares line; sets fSlope, fR2, fN (needs >= 3 points, else NaN)
function linfit(x, y) {
	n = x.length;
	fN = n;
	fSlope = NaN;
	fR2 = NaN;
	if (n < 3) return;
	sx = 0;
	sy = 0;
	sxx = 0;
	sxy = 0;
	syy = 0;
	for (i = 0; i < n; i++) {
		sx = sx + x[i];
		sy = sy + y[i];
		sxx = sxx + x[i] * x[i];
		sxy = sxy + x[i] * y[i];
		syy = syy + y[i] * y[i];
	}
	dx = n * sxx - sx * sx;
	dy = n * syy - sy * sy;
	if (dx == 0) return;
	fSlope = (n * sxy - sx * sy) / dx;
	if (dy > 0) fR2 = pow(n * sxy - sx * sy, 2) / (dx * dy);
	else fR2 = 1;
}
