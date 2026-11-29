extern crate libc;
use libc::*;
extern crate libcc2rs;
use libcc2rs::*;
use std::collections::BTreeMap;
use std::io::{Read, Seek, Write};
use std::os::fd::{AsFd, FromRawFd, IntoRawFd};
use std::rc::Rc;
#[repr(C)]
#[derive(Copy, Clone, VaArg, FnPtrArg)]
pub struct netgen_Vec_3__double_ {
    x: [f64; 3],
}
impl netgen_Vec_3__double_ {
    pub unsafe fn new_1() -> Self {
        let mut this = Self { x: [0_f64; 3] };
        this
    }
    pub unsafe fn new_2(mut ax: f64, mut ay: f64, mut az: f64) -> Self {
        let mut this = Self { x: [0_f64; 3] };
        this.x[(0) as usize] = ax;
        this.x[(1) as usize] = ay;
        this.x[(2) as usize] = az;
        this
    }
    pub unsafe fn operator_call_5(&mut self, mut i: i32) -> *mut f64 {
        return &mut self.x[(i) as usize];
    }
    pub unsafe fn Length2(&self) -> f64 {
        let mut l: f64 = 0_f64;
        {
            let mut i: i32 = 0;
            'loop_: while ((i) < (3)) {
                'for_body: {
                    l += ((self.x[(i) as usize]) * (self.x[(i) as usize]));
                }
                i.postfix_inc();
            }
        }
        return l;
    }
    pub unsafe fn Length(&self) -> f64 {
        return (unsafe { netgen_Vec_3__double_::Length2(self) }).sqrt();
    }
    pub unsafe fn Normalize(&mut self) -> *mut netgen_Vec_3__double_ {
        let mut l: f64 = (unsafe { netgen_Vec_3__double_::Length(self) });
        if ((l) != (0_f64)) {
            {
                let mut i: i32 = 0;
                'loop_: while ((i) < (3)) {
                    'for_body: {
                        self.x[(i) as usize] /= l;
                    }
                    i.postfix_inc();
                }
            }
        }
        return &mut (*(self as *mut netgen_Vec_3__double_));
    }
}
impl Default for netgen_Vec_3__double_ {
    fn default() -> Self {
        unsafe { netgen_Vec_3__double_::new_1() }
    }
}
#[repr(C)]
#[derive(Copy, Clone, VaArg, FnPtrArg)]
pub struct netgen_Point_3__double_ {
    x: [f64; 3],
}
impl netgen_Point_3__double_ {
    pub unsafe fn new_1() -> Self {
        let mut this = Self { x: [0_f64; 3] };
        this
    }
    pub unsafe fn new_2(mut ax: f64, mut ay: f64, mut az: f64) -> Self {
        let mut this = Self { x: [0_f64; 3] };
        this.x[(0) as usize] = ax;
        this.x[(1) as usize] = ay;
        this.x[(2) as usize] = az;
        this
    }
    pub unsafe fn operator_call_4(&mut self, mut i: i32) -> *mut f64 {
        return &mut self.x[(i) as usize];
    }
}
impl Default for netgen_Point_3__double_ {
    fn default() -> Self {
        unsafe { netgen_Point_3__double_::new_1() }
    }
}
#[repr(C)]
#[derive(Copy, Clone, VaArg, FnPtrArg)]
pub struct netgen_Mat_3__3__double_ {
    x: [f64; 9],
}
impl netgen_Mat_3__3__double_ {
    pub unsafe fn new() -> Self {
        let mut this = Self { x: [0_f64; 9] };
        this
    }
    pub unsafe fn operator_assign_2(&mut self, s: *const f64) -> *mut netgen_Mat_3__3__double_ {
        {
            let mut i: i32 = 0;
            'loop_: while ((i) < ((3) * (3))) {
                'for_body: {
                    self.x[(i) as usize] = (*s);
                }
                i.postfix_inc();
            }
        }
        return &mut (*(self as *mut netgen_Mat_3__3__double_));
    }
    pub unsafe fn operator_call_3(&mut self, mut i: i32, mut j: i32) -> *mut f64 {
        return &mut self.x[(((i) * (3)) + (j)) as usize];
    }
    pub unsafe fn operator_call_4(&self, mut i: i32, mut j: i32) -> *const f64 {
        return &self.x[(((i) * (3)) + (j)) as usize];
    }
}
impl Default for netgen_Mat_3__3__double_ {
    fn default() -> Self {
        unsafe { netgen_Mat_3__3__double_::new() }
    }
}
pub unsafe fn operator_add_0(
    mut a: netgen_Vec_3__double_,
    mut b: netgen_Vec_3__double_,
) -> netgen_Vec_3__double_ {
    let mut res: netgen_Vec_3__double_ = netgen_Vec_3__double_::new_1();
    {
        let mut i: i32 = 0;
        'loop_: while ((i) < (3)) {
            'for_body: {
                (*(unsafe { netgen_Vec_3__double_::operator_call_5(&mut res, i) })) =
                    ((*(unsafe { netgen_Vec_3__double_::operator_call_5(&mut a, i) }))
                        + (*(unsafe { netgen_Vec_3__double_::operator_call_5(&mut b, i) })));
            }
            i.postfix_inc();
        }
    }
    return res;
}
pub unsafe fn operator_add_1(
    mut a: netgen_Point_3__double_,
    mut b: netgen_Vec_3__double_,
) -> netgen_Point_3__double_ {
    let mut res: netgen_Point_3__double_ = netgen_Point_3__double_::new_1();
    {
        let mut i: i32 = 0;
        'loop_: while ((i) < (3)) {
            'for_body: {
                (*(unsafe { netgen_Point_3__double_::operator_call_4(&mut res, i) })) =
                    ((*(unsafe { netgen_Point_3__double_::operator_call_4(&mut a, i) }))
                        + (*(unsafe { netgen_Vec_3__double_::operator_call_5(&mut b, i) })));
            }
            i.postfix_inc();
        }
    }
    return res;
}
pub unsafe fn operator_sub_2(
    mut a: netgen_Point_3__double_,
    mut b: netgen_Point_3__double_,
) -> netgen_Vec_3__double_ {
    let mut res: netgen_Vec_3__double_ = netgen_Vec_3__double_::new_1();
    {
        let mut i: i32 = 0;
        'loop_: while ((i) < (3)) {
            'for_body: {
                (*(unsafe { netgen_Vec_3__double_::operator_call_5(&mut res, i) })) =
                    ((*(unsafe { netgen_Point_3__double_::operator_call_4(&mut a, i) }))
                        - (*(unsafe { netgen_Point_3__double_::operator_call_4(&mut b, i) })));
            }
            i.postfix_inc();
        }
    }
    return res;
}
pub unsafe fn operator_mul_3(mut s: f64, mut b: netgen_Vec_3__double_) -> netgen_Vec_3__double_ {
    let mut res: netgen_Vec_3__double_ = netgen_Vec_3__double_::new_1();
    {
        let mut i: i32 = 0;
        'loop_: while ((i) < (3)) {
            'for_body: {
                (*(unsafe { netgen_Vec_3__double_::operator_call_5(&mut res, i) })) =
                    ((s) * (*(unsafe { netgen_Vec_3__double_::operator_call_5(&mut b, i) })));
            }
            i.postfix_inc();
        }
    }
    return res;
}
pub unsafe fn operator_mul_4(mut a: netgen_Vec_3__double_, mut b: netgen_Vec_3__double_) -> f64 {
    let mut sum: f64 = 0_f64;
    {
        let mut i: i32 = 0;
        'loop_: while ((i) < (3)) {
            'for_body: {
                sum += ((*(unsafe { netgen_Vec_3__double_::operator_call_5(&mut a, i) }))
                    * (*(unsafe { netgen_Vec_3__double_::operator_call_5(&mut b, i) })));
            }
            i.postfix_inc();
        }
    }
    return sum;
}
pub unsafe fn Dist2_5(a: *const netgen_Point_3__double_, b: *const netgen_Point_3__double_) -> f64 {
    return (unsafe {
        netgen_Vec_3__double_::Length2(
            &(unsafe {
                let _a: netgen_Point_3__double_ = (*a);
                let _b: netgen_Point_3__double_ = (*b);
                operator_sub_2(_a, _b)
            }),
        )
    });
}
pub unsafe fn Cross_6(
    mut v1: netgen_Vec_3__double_,
    mut v2: netgen_Vec_3__double_,
) -> netgen_Vec_3__double_ {
    return netgen_Vec_3__double_::new_2(
        {
            (((*(unsafe { netgen_Vec_3__double_::operator_call_5(&mut v1, 1) }))
                * (*(unsafe { netgen_Vec_3__double_::operator_call_5(&mut v2, 2) })))
                - ((*(unsafe { netgen_Vec_3__double_::operator_call_5(&mut v1, 2) }))
                    * (*(unsafe { netgen_Vec_3__double_::operator_call_5(&mut v2, 1) }))))
        },
        {
            (((*(unsafe { netgen_Vec_3__double_::operator_call_5(&mut v1, 2) }))
                * (*(unsafe { netgen_Vec_3__double_::operator_call_5(&mut v2, 0) })))
                - ((*(unsafe { netgen_Vec_3__double_::operator_call_5(&mut v1, 0) }))
                    * (*(unsafe { netgen_Vec_3__double_::operator_call_5(&mut v2, 2) }))))
        },
        {
            (((*(unsafe { netgen_Vec_3__double_::operator_call_5(&mut v1, 0) }))
                * (*(unsafe { netgen_Vec_3__double_::operator_call_5(&mut v2, 1) })))
                - ((*(unsafe { netgen_Vec_3__double_::operator_call_5(&mut v1, 1) }))
                    * (*(unsafe { netgen_Vec_3__double_::operator_call_5(&mut v2, 0) }))))
        },
    );
}
pub unsafe fn Det_7(m: *const netgen_Mat_3__3__double_) -> f64 {
    return ((((((((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 0, 0) }))
        * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 1, 1) })))
        * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 2, 2) })))
        + (((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 1, 0) }))
            * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 2, 1) })))
            * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 0, 2) }))))
        + (((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 2, 0) }))
            * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 0, 1) })))
            * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 1, 2) }))))
        - (((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 0, 0) }))
            * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 2, 1) })))
            * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 1, 2) }))))
        - (((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 1, 0) }))
            * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 0, 1) })))
            * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 2, 2) }))))
        - (((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 2, 0) }))
            * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 1, 1) })))
            * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 0, 2) }))));
}
pub unsafe fn CalcInverse_8(
    m: *const netgen_Mat_3__3__double_,
    inv: *mut netgen_Mat_3__3__double_,
) {
    let mut det: f64 = (unsafe { Det_7(m) });
    if ((det) == (0_f64)) {
        (unsafe {
            let mut _s: f64 = 0_f64;
            netgen_Mat_3__3__double_::operator_assign_2(&mut (*inv), &mut _s)
        });
        return;
    }
    let mut idet: f64 = ((1_f64) / (det));
    (*(unsafe { netgen_Mat_3__3__double_::operator_call_3(&mut (*inv), 0, 0) })) = ((idet)
        * (((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 1, 1) }))
            * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 2, 2) })))
            - ((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 1, 2) }))
                * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 2, 1) })))));
    (*(unsafe { netgen_Mat_3__3__double_::operator_call_3(&mut (*inv), 1, 0) })) = ((-idet)
        * (((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 1, 0) }))
            * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 2, 2) })))
            - ((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 1, 2) }))
                * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 2, 0) })))));
    (*(unsafe { netgen_Mat_3__3__double_::operator_call_3(&mut (*inv), 2, 0) })) = ((idet)
        * (((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 1, 0) }))
            * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 2, 1) })))
            - ((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 1, 1) }))
                * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 2, 0) })))));
    (*(unsafe { netgen_Mat_3__3__double_::operator_call_3(&mut (*inv), 0, 1) })) = ((-idet)
        * (((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 0, 1) }))
            * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 2, 2) })))
            - ((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 0, 2) }))
                * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 2, 1) })))));
    (*(unsafe { netgen_Mat_3__3__double_::operator_call_3(&mut (*inv), 1, 1) })) = ((idet)
        * (((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 0, 0) }))
            * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 2, 2) })))
            - ((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 0, 2) }))
                * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 2, 0) })))));
    (*(unsafe { netgen_Mat_3__3__double_::operator_call_3(&mut (*inv), 2, 1) })) = ((-idet)
        * (((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 0, 0) }))
            * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 2, 1) })))
            - ((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 0, 1) }))
                * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 2, 0) })))));
    (*(unsafe { netgen_Mat_3__3__double_::operator_call_3(&mut (*inv), 0, 2) })) = ((idet)
        * (((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 0, 1) }))
            * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 1, 2) })))
            - ((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 0, 2) }))
                * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 1, 1) })))));
    (*(unsafe { netgen_Mat_3__3__double_::operator_call_3(&mut (*inv), 1, 2) })) = ((-idet)
        * (((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 0, 0) }))
            * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 1, 2) })))
            - ((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 0, 2) }))
                * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 1, 0) })))));
    (*(unsafe { netgen_Mat_3__3__double_::operator_call_3(&mut (*inv), 2, 2) })) = ((idet)
        * (((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 0, 0) }))
            * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 1, 1) })))
            - ((*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 0, 1) }))
                * (*(unsafe { netgen_Mat_3__3__double_::operator_call_4(&(*m), 1, 0) })))));
}
pub unsafe fn Fastatan2_9(mut x: f64, mut y: f64) -> f64 {
    if ((y) > (0_f64)) {
        if ((x) > (0_f64)) {
            return ((y) / ((x) + (y)));
        } else {
            return ((1_f64) - ((x) / ((y) - (x))));
        }
    } else if ((y) < (0_f64)) {
        if ((x) < (0_f64)) {
            return ((2_f64) + ((y) / ((x) + (y))));
        } else {
            return ((3_f64) - ((x) / ((y) - (x))));
        }
    } else {
        if ((x) >= (0_f64)) {
            return 0_f64;
        } else {
            return 2_f64;
        }
    }
    panic!("ub: non-void function does not return a value")
}
pub unsafe fn CalcTriangleCenter_10(
    p1: *const netgen_Point_3__double_,
    p2: *const netgen_Point_3__double_,
    p3: *const netgen_Point_3__double_,
) -> netgen_Point_3__double_ {
    let mut a: netgen_Vec_3__double_ = (unsafe {
        let _a: netgen_Point_3__double_ = (*p2);
        let _b: netgen_Point_3__double_ = (*p1);
        operator_sub_2(_a, _b)
    });
    let mut b: netgen_Vec_3__double_ = (unsafe {
        let _a: netgen_Point_3__double_ = (*p3);
        let _b: netgen_Point_3__double_ = (*p1);
        operator_sub_2(_a, _b)
    });
    let mut n: netgen_Vec_3__double_ = (unsafe { Cross_6(a, b) });
    let mut nn: f64 = (unsafe {
        let _a: netgen_Vec_3__double_ = n;
        let _b: netgen_Vec_3__double_ = n;
        operator_mul_4(_a, _b)
    });
    if ((nn) == (0_f64)) {
        return (*p1);
    }
    let mut r: netgen_Vec_3__double_ = (unsafe {
        let _s: f64 = ((1_f64) / ((2_f64) * (nn)));
        operator_mul_3(
            _s,
            (unsafe {
                let _a: netgen_Vec_3__double_ = (unsafe {
                    let _s: f64 = (unsafe {
                        let _a: netgen_Vec_3__double_ = b;
                        let _b: netgen_Vec_3__double_ = b;
                        operator_mul_4(_a, _b)
                    });
                    operator_mul_3(_s, (unsafe { Cross_6(n, a) }))
                });
                let _b: netgen_Vec_3__double_ = (unsafe {
                    let _s: f64 = (unsafe {
                        let _a: netgen_Vec_3__double_ = a;
                        let _b: netgen_Vec_3__double_ = a;
                        operator_mul_4(_a, _b)
                    });
                    operator_mul_3(_s, (unsafe { Cross_6(b, n) }))
                });
                operator_add_0(_a, _b)
            }),
        )
    });
    return (unsafe {
        let _a: netgen_Point_3__double_ = (*p1);
        let _b: netgen_Vec_3__double_ = r;
        operator_add_1(_a, _b)
    });
}
pub static mut seed_11: std::cell::LazyCell<u32> =
    std::cell::LazyCell::new(|| unsafe { 12345_u32 });
pub unsafe fn rnd_12() -> f64 {
    (*std::cell::LazyCell::force_mut(&mut *&raw mut seed_11)) =
        ((*std::cell::LazyCell::force_mut(&mut *&raw mut seed_11))
            .wrapping_mul((1103515245_u32 as u32)))
        .wrapping_add((12345_u32 as u32));
    return (((((*std::cell::LazyCell::force_mut(&mut *&raw mut seed_11)) >> (8)) & (65535_u32))
        as f64)
        / (65536_f64));
}
pub fn main() {
    unsafe {
        __cpp2rust_init_globals();
        libcc2rs::cpp2rust_exit(main_0() as i32);
    }
}
unsafe fn main_0() -> i32 {
    let mut checksum: f64 = 0_f64;
    let N: i32 = 2000000;
    {
        let mut k: i32 = 0;
        'loop_: while ((k) < (N)) {
            'for_body: {
                let mut p1: netgen_Point_3__double_ = netgen_Point_3__double_::new_2(
                    { (unsafe { rnd_12() }) },
                    { (unsafe { rnd_12() }) },
                    { (unsafe { rnd_12() }) },
                );
                let mut p2: netgen_Point_3__double_ = netgen_Point_3__double_::new_2(
                    { (unsafe { rnd_12() }) },
                    { (unsafe { rnd_12() }) },
                    { (unsafe { rnd_12() }) },
                );
                let mut p3: netgen_Point_3__double_ = netgen_Point_3__double_::new_2(
                    { (unsafe { rnd_12() }) },
                    { (unsafe { rnd_12() }) },
                    { (unsafe { rnd_12() }) },
                );
                let mut c: netgen_Point_3__double_ =
                    (unsafe { CalcTriangleCenter_10(&p1, &p2, &p3) });
                checksum += ((unsafe { Dist2_5(&c, &p1) }) * (1e-06_f64));
                let mut m: netgen_Mat_3__3__double_ = netgen_Mat_3__3__double_::new();
                let mut inv: netgen_Mat_3__3__double_ = netgen_Mat_3__3__double_::new();
                {
                    let mut i: i32 = 0;
                    'loop_: while ((i) < (3)) {
                        'for_body: {
                            {
                                let mut j: i32 = 0;
                                'loop_: while ((j) < (3)) {
                                    'for_body: {
                                        (*(unsafe {
                                            netgen_Mat_3__3__double_::operator_call_3(&mut m, i, j)
                                        })) = ((unsafe { rnd_12() })
                                            + (if ((i) == (j)) { 1_f64 } else { 0_f64 }));
                                    }
                                    j.postfix_inc();
                                }
                            }
                        }
                        i.postfix_inc();
                    }
                }
                (unsafe { CalcInverse_8(&m, &mut inv) });
                checksum +=
                    ((*(unsafe { netgen_Mat_3__3__double_::operator_call_3(&mut inv, 0, 0) }))
                        + (unsafe { Det_7(&m) }));
                let mut v: netgen_Vec_3__double_ = netgen_Vec_3__double_::new_2(
                    { ((unsafe { rnd_12() }) - (0.5_f64)) },
                    { ((unsafe { rnd_12() }) - (0.5_f64)) },
                    { ((unsafe { rnd_12() }) - (0.5_f64)) },
                );
                (unsafe { netgen_Vec_3__double_::Normalize(&mut v) });
                checksum += (unsafe {
                    let _x: f64 = (*(unsafe { netgen_Vec_3__double_::operator_call_5(&mut v, 0) }));
                    let _y: f64 = (*(unsafe { netgen_Vec_3__double_::operator_call_5(&mut v, 1) }));
                    Fastatan2_9(_x, _y)
                });
            }
            k.postfix_inc();
        }
    }
    (unsafe {
        libc::printf(
            c"checksum = %.10f\n".as_ptr() as *const libc::c_char,
            (checksum),
        )
    });
    return 0;
}
pub unsafe fn __cpp2rust_init_globals() {
    std::cell::LazyCell::force(&*&raw const seed_11);
}
