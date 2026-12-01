//! The profiler (`NgProfiler`, `Timer`, `RegionTimer` of `profiler.cpp`):
//! named timers counting calls and time, printed as upstream prints them.

use std::io::Write;
use std::sync::Mutex;
use std::time::Instant;

/// The number of timers (`NgProfiler::SIZE`).
pub const SIZE: usize = 8 * 1024;

#[derive(Clone, Debug, Default)]
struct TimerVal {
    tottime: f64,
    starttime: Option<Instant>,
    count: i64,
    flops: f64,
    loads: f64,
    stores: f64,
    usedcounter: i32,
    name: String,
}

static TIMERS: Mutex<Vec<TimerVal>> = Mutex::new(Vec::new());

fn timers() -> std::sync::MutexGuard<'static, Vec<TimerVal>> {
    let mut t = TIMERS.lock().unwrap_or_else(std::sync::PoisonError::into_inner);
    if t.is_empty() {
        t.resize(SIZE, TimerVal::default());
    }
    t
}

/// The profiler's functions (`NgProfiler`).
pub struct NgProfiler;

impl NgProfiler {
    /// A new timer named `name`, taken from the top of the free ones; timer
    /// 0 when none is left (`CreateTimer`).
    pub fn create_timer(name: &str) -> usize {
        let mut t = timers();
        for i in (1..SIZE).rev() {
            if t[i].usedcounter == 0 {
                t[i].usedcounter = 1;
                t[i].name = name.to_owned();
                return i;
            }
        }
        0
    }

    /// Starts timer `nr` (`StartTimer`), recording it while tracing.
    pub fn start_timer(nr: usize) {
        {
            let mut t = timers();
            t[nr].starttime = Some(Instant::now());
            t[nr].count += 1;
        }
        crate::paje::timer_event(nr, crate::taskmanager::current_thread(), -1, true);
    }

    /// Stops timer `nr`, adding the time since its start (`StopTimer`).
    pub fn stop_timer(nr: usize) {
        {
            let mut t = timers();
            if let Some(s) = t[nr].starttime.take() {
                t[nr].tottime += s.elapsed().as_secs_f64();
            }
        }
        crate::paje::timer_event(nr, crate::taskmanager::current_thread(), -1, false);
    }

    /// The name of timer `nr` (`GetName`).
    pub fn name(nr: usize) -> String {
        timers().get(nr).map(|t| t.name.clone()).unwrap_or_default()
    }

    /// Adds floating point operations to timer `nr` (`AddFlops`).
    pub fn add_flops(nr: usize, flops: f64) {
        timers()[nr].flops += flops;
    }

    /// Adds loads to timer `nr` (`AddLoads`).
    pub fn add_loads(nr: usize, loads: f64) {
        timers()[nr].loads += loads;
    }

    /// Adds stores to timer `nr` (`AddStores`).
    pub fn add_stores(nr: usize, stores: f64) {
        timers()[nr].stores += stores;
    }

    /// The calls and total time of timer `nr`.
    pub fn get(nr: usize) -> (i64, f64) {
        let t = timers();
        (t[nr].count, t[nr].tottime)
    }

    /// Clears all counts and times, keeping the names (`Reset`).
    pub fn reset() {
        for t in timers().iter_mut() {
            t.tottime = 0.0;
            t.count = 0;
            t.flops = 0.0;
            t.loads = 0.0;
            t.stores = 0.0;
        }
    }

    /// Writes the timers that were used, as upstream (`Print`).
    ///
    /// # Errors
    ///
    /// If writing fails.
    pub fn print(out: &mut impl Write) -> std::io::Result<()> {
        let t = timers();
        for (i, t) in t.iter().enumerate() {
            if t.count != 0 || t.usedcounter != 0 {
                write!(out, "job {i:3} calls {:8}, time {:6.4} sec", t.count, t.tottime)?;
                if t.flops != 0.0 {
                    write!(out, ", MFlops = {:6.2}", t.flops / t.tottime * 1e-6)?;
                }
                if t.loads != 0.0 {
                    write!(out, ", MLoads = {:6.2}", t.loads / t.tottime * 1e-6)?;
                }
                if t.stores != 0.0 {
                    write!(out, ", MStores = {:6.2}", t.stores / t.tottime * 1e-6)?;
                }
                if t.usedcounter != 0 {
                    write!(out, " {}", t.name)?;
                }
                writeln!(out)?;
            }
        }
        Ok(())
    }
}

/// A named timer (`Timer`), created on first use.
pub struct Timer {
    name: &'static str,
    nr: std::sync::OnceLock<usize>,
}

impl Timer {
    /// A timer named `name`.
    pub const fn new(name: &'static str) -> Self {
        Self { name, nr: std::sync::OnceLock::new() }
    }

    /// Its number in the profiler.
    pub fn nr(&self) -> usize {
        *self.nr.get_or_init(|| NgProfiler::create_timer(self.name))
    }

    /// Starts it.
    pub fn start(&self) {
        NgProfiler::start_timer(self.nr());
    }

    /// Stops it.
    pub fn stop(&self) {
        NgProfiler::stop_timer(self.nr());
    }
}

/// Times a region: starts the timer, stops it when dropped
/// (`RegionTimer`).
pub struct RegionTimer<'a>(&'a Timer);

impl<'a> RegionTimer<'a> {
    /// Starts `t`.
    pub fn new(t: &'a Timer) -> Self {
        t.start();
        Self(t)
    }
}

impl Drop for RegionTimer<'_> {
    fn drop(&mut self) {
        self.0.stop();
    }
}
