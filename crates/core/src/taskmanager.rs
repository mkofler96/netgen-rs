//! The task manager (`TaskManager`, `ParallelJob`, `ParallelFor`,
//! `ParallelForRange` of `taskmanager.hpp`/`.cpp`): jobs of numbered tasks
//! run on worker threads while a task manager is active, and one after the
//! other, in order, otherwise (as upstream without a task manager or with
//! one thread). Ranges are split among tasks as `T_Range::Split` does.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

static NUM_THREADS: Mutex<Option<usize>> = Mutex::new(None);

thread_local! {
    static THREAD_NR: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// The number of the thread running this code in the current job (0 for
/// the main thread).
pub fn current_thread() -> usize {
    THREAD_NR.with(std::cell::Cell::get)
}
static MAX_THREADS: AtomicUsize = AtomicUsize::new(0);

/// A half-open index range (`T_Range<size_t>`, `IntRange`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct IntRange {
    /// The first index.
    pub first: usize,
    /// One past the last index.
    pub next: usize,
}

impl IntRange {
    /// `[first, next)`.
    pub fn new(first: usize, next: usize) -> Self {
        Self { first, next }
    }

    /// Part `nr` of `tot` parts (`Split`): from `first + nr * size / tot`
    /// to `first + (nr + 1) * size / tot`.
    pub fn split(&self, nr: usize, tot: usize) -> Self {
        let diff = self.next - self.first;
        Self { first: self.first + nr * diff / tot, next: self.first + (nr + 1) * diff / tot }
    }

    /// The indices.
    pub fn iter(&self) -> std::ops::Range<usize> {
        self.first..self.next
    }
}

/// Which task of a job runs (`TaskInfo`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TaskInfo {
    /// The task's number.
    pub task_nr: usize,
    /// The number of tasks.
    pub ntasks: usize,
    /// The thread running it.
    pub thread_nr: usize,
    /// The number of threads.
    pub nthreads: usize,
}

/// Sets the number of threads the next task manager gets
/// (`TaskManager::SetNumThreads`); 0 means the machine's.
pub fn set_num_threads(n: usize) {
    MAX_THREADS.store(n, Ordering::Relaxed);
}

/// The active task manager's threads, 1 without one (`GetNumThreads`).
pub fn get_num_threads() -> usize {
    NUM_THREADS.lock().unwrap_or_else(std::sync::PoisonError::into_inner).unwrap_or(1)
}

/// Starts a task manager with `n` threads (default: [`set_num_threads`],
/// else the machine's); returns them (`EnterTaskManager`).
pub fn enter_task_manager(n: Option<usize>) -> usize {
    let n = n.unwrap_or_else(|| match MAX_THREADS.load(Ordering::Relaxed) {
        0 => std::thread::available_parallelism().map_or(1, usize::from),
        m => m,
    });
    *NUM_THREADS.lock().unwrap_or_else(std::sync::PoisonError::into_inner) = Some(n.max(1));
    n.max(1)
}

/// Stops the task manager (`ExitTaskManager`).
pub fn exit_task_manager() {
    *NUM_THREADS.lock().unwrap_or_else(std::sync::PoisonError::into_inner) = None;
}

/// Runs `alg` with a task manager (`RunWithTaskManager`), stopping it
/// afterwards unless one was active before.
pub fn run_with_task_manager<R>(alg: impl FnOnce() -> R) -> R {
    let was = NUM_THREADS.lock().unwrap_or_else(std::sync::PoisonError::into_inner).is_some();
    if !was {
        enter_task_manager(None);
    }
    let r = alg();
    if !was {
        exit_task_manager();
    }
    r
}

/// Runs tasks `0..ntasks` of `f` (`ParallelJob`); `None` tasks: one per
/// thread. Without a task manager (or with one thread) they run one after
/// the other, in order, on this thread.
pub fn parallel_job<F: Fn(TaskInfo) + Sync>(f: F, ntasks: Option<usize>) {
    let nthreads = get_num_threads();
    let ntasks = ntasks.unwrap_or(nthreads).max(1);
    if nthreads <= 1 {
        for task_nr in 0..ntasks {
            f(TaskInfo { task_nr, ntasks, thread_nr: 0, nthreads: 1 });
        }
        return;
    }
    let job = crate::paje::start_job(std::any::type_name::<F>());
    let next = AtomicUsize::new(0);
    std::thread::scope(|s| {
        for thread_nr in 0..nthreads.min(ntasks) {
            let (f, next) = (&f, &next);
            s.spawn(move || {
                THREAD_NR.with(|t| t.set(thread_nr));
                loop {
                    let task_nr = next.fetch_add(1, Ordering::Relaxed);
                    if task_nr >= ntasks {
                        break;
                    }
                    crate::paje::job_task(thread_nr, job, task_nr, true);
                    f(TaskInfo { task_nr, ntasks, thread_nr, nthreads });
                    crate::paje::job_task(thread_nr, job, task_nr, false);
                }
            });
        }
    });
    crate::paje::stop_job(job);
}

/// `f` for every index of `r`, the range split among the tasks
/// (`ParallelFor`).
pub fn parallel_for(r: IntRange, f: impl Fn(usize) + Sync, ntasks: Option<usize>) {
    parallel_job(
        |ti| {
            for i in r.split(ti.task_nr, ti.ntasks).iter() {
                f(i);
            }
        },
        ntasks,
    );
}

/// `f` for each task's part of `r` (`ParallelForRange`; without a task
/// manager one task gets all of it, as upstream's default of 0 tasks
/// becomes 1).
pub fn parallel_for_range(r: IntRange, f: impl Fn(IntRange) + Sync, ntasks: Option<usize>) {
    parallel_job(|ti| f(r.split(ti.task_nr, ti.ntasks)), ntasks);
}
