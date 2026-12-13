//! Field lines of a vector field on a mesh (`fieldlines.cpp`): explicit
//! Runge-Kutta steppers with step size control, lines traced through the
//! elements from start points, cut into drawable segments.

use netgen_gprim::{dist, Point3, Vec3};
use netgen_mesh::Mesh;

use crate::pointsearch::PointSearch;
use netgen_gprim::math::libm;

/// An explicit Runge-Kutta method with step size control by step
/// doubling (`RKStepper`).
#[derive(Clone, Debug)]
pub struct RkStepper {
    rktype: i32,
    c: Vec<f64>,
    b: Vec<f64>,
    /// `a[i - 2][j - 1]` for upstream's 1-based `a(i, j)`, `j < i`
    a: Vec<Vec<f64>>,
    steps: usize,
    order: i32,
    tolerance: f64,
    k: Vec<Vec3>,
    stepcount: usize,
    h: f64,
    startt: f64,
    startt_bak: f64,
    startval: Point3,
    startval_bak: Point3,
    adaptive: bool,
    adrun: i32,
    valh: Point3,
    notrestarted: i32,
}

impl RkStepper {
    /// Explicit Euler (0), Euler-Cauchy (1), Simpson (2) or the classical
    /// Runge-Kutta method (3) (`RKStepper(type)`); other types have no
    /// stages.
    pub fn new(rktype: i32) -> Self {
        let (c, b, a, steps): (Vec<f64>, Vec<f64>, Vec<Vec<f64>>, usize) = match rktype {
            0 => (vec![0.0], vec![1.0], vec![], 1),
            1 => (vec![0.0, 0.5], vec![0.0, 1.0], vec![vec![0.5]], 2),
            2 => (vec![0.0, 1.0, 0.5], vec![1. / 6., 1. / 6., 2. / 3.], vec![vec![1.0], vec![0.25, 0.25]], 3),
            3 => (
                vec![0.0, 0.5, 0.5, 1.0],
                vec![1. / 6., 1. / 3., 1. / 3., 1. / 6.],
                vec![vec![0.5], vec![0.0, 0.5], vec![0.0, 0.0, 1.0]],
                4,
            ),
            _ => (vec![], vec![], vec![], 0),
        };
        Self {
            rktype,
            c,
            b,
            a,
            steps,
            order: steps as i32,
            tolerance: 1e100,
            k: vec![Vec3::new(0.0, 0.0, 0.0); steps],
            stepcount: 0,
            h: 0.0,
            startt: 0.0,
            startt_bak: 0.0,
            startval: Point3::splat(0.0),
            startval_bak: Point3::splat(0.0),
            adaptive: false,
            adrun: 0,
            valh: Point3::splat(0.0),
            notrestarted: 0,
        }
    }

    /// A fresh stepper of the same type and tolerance (the copy
    /// constructor).
    pub fn fresh(&self) -> Self {
        let mut s = Self::new(self.rktype);
        s.tolerance = self.tolerance;
        s
    }

    /// Sets the error tolerance of the step size control.
    pub fn set_tolerance(&mut self, tol: f64) {
        self.tolerance = tol;
    }

    fn a(&self, i: usize, j: usize) -> f64 {
        self.a[i - 2][j - 1]
    }

    /// Starts a step from `startval` at `startt` with step size `h`
    /// (`StartNextValCalc`).
    pub fn start_next_val_calc(&mut self, startval: Point3, startt: f64, h: f64, adaptive: bool) {
        self.stepcount = 0;
        self.h = h;
        self.startt = startt;
        self.startval = startval;
        self.adaptive = adaptive;
        self.adrun = 0;
    }

    /// The next point and time to evaluate the field at; `true` when the
    /// step is finished, `val` then being its result and `ah` the next step
    /// size (`GetNextData`).
    pub fn get_next_data(&mut self, val: &mut Point3, t: &mut f64, ah: &mut f64) -> bool {
        let mut finished = false;
        if self.stepcount <= self.steps && self.stepcount > 0 {
            *t = self.startt + self.c[self.stepcount - 1] * self.h;
            *val = self.startval;
            for i in 0..self.stepcount - 1 {
                *val += self.h * self.a(self.stepcount, i + 1) * self.k[i];
            }
        }
        if self.stepcount == self.steps {
            *val = self.startval;
            for i in 0..self.steps {
                *val += self.h * self.b[i] * self.k[i];
            }
            if self.adaptive {
                if self.adrun == 0 {
                    self.stepcount = 0;
                    self.h *= 0.5;
                    self.adrun = 1;
                    self.valh = *val;
                } else if self.adrun == 1 {
                    self.stepcount = 0;
                    self.startval_bak = self.startval;
                    self.startval = *val;
                    self.startt_bak = self.startt;
                    self.startt += self.h;
                    self.adrun = 2;
                } else if self.adrun == 2 {
                    let valh2 = *val;
                    *val = valh2 + 1. / (libm::pow(2.0, f64::from(self.order)) - 1.) * (valh2 - self.valh);
                    let err = (*val - self.valh).length();
                    let mut fac = 0.7 * libm::pow(self.tolerance / err, 1. / (f64::from(self.order) + 1.));
                    if fac > 1.3 {
                        fac = 1.3;
                    }
                    if fac < 1.0 || self.notrestarted >= 2 {
                        *ah = 2. * self.h * fac;
                    }
                    if err < self.tolerance {
                        finished = true;
                        self.notrestarted += 1;
                    } else {
                        self.notrestarted = 0;
                        let (sv, st, a) = (self.startval_bak, self.startt_bak, *ah);
                        self.start_next_val_calc(sv, st, a, self.adaptive);
                    }
                }
            } else {
                *t = self.startt + self.h;
                finished = true;
            }
        }
        if self.stepcount == 0 {
            *t = self.startt + self.c[0] * self.h;
            *val = self.startval;
        }
        finished
    }

    /// Feeds the field at the point of [`RkStepper::get_next_data`]
    /// (`FeedNextF`).
    pub fn feed_next_f(&mut self, f: Vec3) {
        self.k[self.stepcount] = f;
        self.stepcount += 1;
    }
}

/// The field: for an element and the local coordinates of a point in it,
/// the field vector and whether to draw there.
pub type VectorFunction<'f> = dyn Fn(usize, &[f64; 3]) -> (bool, Vec3) + 'f;

/// One traced line: points, field magnitudes, draw flags and where each
/// direction starts (`Calc`'s output).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct FieldLine {
    /// The points.
    pub points: Vec<Point3>,
    /// The field magnitude at each point.
    pub vals: Vec<f64>,
    /// Draw the segment at each point?
    pub drawelems: Vec<bool>,
    /// The first point of each direction, then the number of points.
    pub dirstart: Vec<usize>,
}

/// Field line computation (`FieldLineCalc`).
pub struct FieldLineCalc<'m, 'f> {
    search: PointSearch<'m>,
    func: &'f VectorFunction<'f>,
    stepper: RkStepper,
    values: Vec<f64>,
    pstart: Vec<Point3>,
    pend: Vec<Point3>,
    maxlength: f64,
    maxpoints: i32,
    direction: i32,
    rad: f64,
    critical_value: f64,
    thickness: f64,
}

impl<'m, 'f> FieldLineCalc<'m, 'f> {
    /// Field lines of `func` in `mesh` (topology updated): at most
    /// `rel_length` times the mesh diameter long and with at most
    /// `maxpoints` points, `rk_type` as for [`RkStepper::new`], forward
    /// (1), backward (-1) or both ways (0); non-positive relative values
    /// take the defaults 0.5, 0.0015 and 1.5e-3 (`FieldLineCalc`).
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        mesh: &'m Mesh,
        func: &'f VectorFunction<'f>,
        rel_length: f64,
        maxpoints: i32,
        rel_thickness: f64,
        rel_tolerance: f64,
        rk_type: i32,
        direction: i32,
    ) -> Self {
        let search = PointSearch::new(mesh);
        let (pmin, pmax) = search.bounding_box();
        let rad = 0.5 * dist(&pmin, &pmax);
        let mut maxlength = if rel_length > 0.0 { rel_length } else { 0.5 };
        maxlength *= 2. * rad;
        let mut thickness = if rel_thickness > 0.0 { rel_thickness } else { 0.0015 };
        thickness *= 2. * rad;
        let mut auxtolerance = if rel_tolerance > 0.0 { rel_tolerance } else { 1.5e-3 };
        auxtolerance *= 2. * rad;
        let mut stepper = RkStepper::new(rk_type);
        stepper.set_tolerance(auxtolerance);
        let mut maxpoints = maxpoints;
        if direction == 0 {
            maxlength *= 0.5;
            maxpoints /= 2;
        }
        Self {
            search,
            func,
            stepper,
            values: Vec::new(),
            pstart: Vec::new(),
            pend: Vec::new(),
            maxlength,
            maxpoints,
            direction,
            rad,
            critical_value: -1.0,
            thickness,
        }
    }

    /// Lines starting where the field is weaker than `val` are skipped
    /// (`SetCriticalValue`).
    pub fn set_critical_value(&mut self, val: f64) {
        self.critical_value = val;
    }

    /// Segment start points.
    pub fn pstart(&self) -> &[Point3] {
        &self.pstart
    }

    /// Segment end points.
    pub fn pend(&self) -> &[Point3] {
        &self.pend
    }

    /// Mean field magnitude per segment.
    pub fn values(&self) -> &[f64] {
        &self.values
    }

    /// The line thickness.
    pub fn thickness(&self) -> f64 {
        self.thickness
    }

    /// The element containing `p` and the local coordinates
    /// (`GetVolElement`).
    fn element_of(&mut self, p: &Point3, lami: &mut [f64; 3]) -> Option<usize> {
        if self.search.mesh().dimension() == 3 {
            self.search.element_of_point(p, lami, None, true, true, 1e-4)
        } else {
            self.search.surface_element_of_point(p, lami, None, true, true)
        }
    }

    /// Traces the line through `startpoint` (`Calc`).
    pub fn calc(&mut self, startpoint: &Point3) -> FieldLine {
        let mut stepper = self.stepper.fresh();
        let mut line = FieldLine { dirstart: vec![0], ..FieldLine::default() };
        let mut startlami = [0.0; 3];
        let Some(startelnr) = self.element_of(startpoint, &mut startlami) else { return line };
        let (startdraw, startv) = (self.func)(startelnr, &startlami);
        let startval = startv.length();
        if self.critical_value > 0.0 && startval.abs() < self.critical_value {
            return line;
        }
        for dir in [1, -1] {
            if dir * self.direction < 0 {
                continue;
            }
            line.points.push(*startpoint);
            line.vals.push(startval);
            line.drawelems.push(startdraw);
            let mut h = 0.001 * self.rad / startval;
            let mut v = startv;
            if dir == -1 {
                v = -1.0 * v;
            }
            let mut elnr = Some(startelnr);
            let mut lami = startlami;
            let mut length = 0.0;
            while length < self.maxlength {
                if v.length() < 1e-12 * self.rad {
                    break;
                }
                let mut dummyt = 0.0;
                stepper.start_next_val_calc(*line.points.last().expect("point"), dummyt, h, true);
                stepper.feed_next_f(v);
                let mut drawelem = false;
                let mut newp = Point3::splat(0.0);
                while !stepper.get_next_data(&mut newp, &mut dummyt, &mut h) && elnr.is_some() {
                    elnr = self.element_of(&newp, &mut lami);
                    if let Some(e) = elnr {
                        let (d, fv) = (self.func)(e, &lami);
                        drawelem = d;
                        v = fv;
                        if dir == -1 {
                            v = -1.0 * v;
                        }
                        stepper.feed_next_f(v);
                    }
                }
                if elnr.is_none() {
                    break;
                }
                line.points.push(newp);
                line.vals.push(v.length());
                line.drawelems.push(drawelem);
                if self.maxpoints > 0 && line.points.len() as i32 >= self.maxpoints {
                    break;
                }
                length += h * line.vals.last().expect("value");
            }
            line.dirstart.push(line.points.len());
        }
        line
    }

    fn segments(line: &FieldLine, pstart: &mut Vec<Point3>, pend: &mut Vec<Point3>, values: &mut Vec<f64>) -> bool {
        let mut usable = false;
        for j in 1..line.dirstart.len() {
            for k in line.dirstart[j - 1]..line.dirstart[j].saturating_sub(1) {
                if !line.drawelems[k] || !line.drawelems[k + 1] {
                    continue;
                }
                usable = true;
                pstart.push(line.points[k]);
                pend.push(line.points[k + 1]);
                values.push(0.5 * (line.vals[k] + line.vals[k + 1]));
            }
        }
        usable
    }

    /// The segments of the first `numlines` lines with segments from the
    /// start points (`GenerateFieldLines`, not randomized).
    pub fn generate_field_lines(&mut self, potential_startpoints: &[Point3], numlines: usize) {
        self.pstart.clear();
        self.pend.clear();
        self.values.clear();
        let dim = self.search.mesh().dimension();
        self.search.build_element_search_tree(dim);
        let mut calculated = 0;
        for p in potential_startpoints {
            if calculated >= numlines {
                break;
            }
            let line = self.calc(p);
            let (mut s, mut e, mut v) = (Vec::new(), Vec::new(), Vec::new());
            if Self::segments(&line, &mut s, &mut e, &mut v) {
                self.pstart.append(&mut s);
                self.pend.append(&mut e);
                self.values.append(&mut v);
                calculated += 1;
            }
        }
    }

    /// `GenerateFieldLines` randomized: each line's critical value is a
    /// random fraction (from `random`, in [0, 1], upstream's
    /// `rand()/RAND_MAX`) of the mean field magnitude at the start points
    /// times their number over `numlines`.
    pub fn generate_field_lines_randomized(
        &mut self,
        potential_startpoints: &[Point3],
        numlines: usize,
        random: &mut dyn FnMut() -> f64,
    ) {
        self.pstart.clear();
        self.pend.clear();
        self.values.clear();
        let dim = self.search.mesh().dimension();
        self.search.build_element_search_tree(dim);
        let mut sum = 0.0;
        for p in potential_startpoints {
            let mut lami = [0.0; 3];
            let Some(elnr) = self.element_of(p, &mut lami) else { continue };
            sum += (self.func)(elnr, &lami).1.length();
        }
        let crit = sum / numlines as f64;
        let mut calculated = 0;
        for p in potential_startpoints {
            self.set_critical_value(random() * crit);
            if calculated >= numlines {
                break;
            }
            let line = self.calc(p);
            let (pstart, pend, values) = (&mut self.pstart, &mut self.pend, &mut self.values);
            if Self::segments(&line, pstart, pend, values) {
                calculated += 1;
            }
        }
    }
}
