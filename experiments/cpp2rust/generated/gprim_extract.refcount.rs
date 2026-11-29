extern crate libcc2rs;
use libcc2rs::*;
use std::cell::RefCell;
use std::collections::BTreeMap;
use std::io::prelude::*;
use std::io::{Read, Seek, Write};
use std::os::fd::AsFd;
use std::rc::{Rc, Weak};
#[derive(Clone, Record, ByteRepr, VaArg, FnPtrArg)]
#[byte_size(24)]
pub struct netgen_Vec_3__double_ {
    #[offset(0)]
    #[byte_size(24)]
    x: Box<[f64]>,
}
impl netgen_Vec_3__double_ {
    pub fn new_1() -> Self {
        let __this: netgen_Vec_3__double_ = Self {
            x: (0..3).map(|_| 0_f64).collect::<Box<[f64]>>(),
        };
        __this
    }
    pub fn new_2(mut ax: f64, mut ay: f64, mut az: f64) -> Self {
        let __this: Value<netgen_Vec_3__double_> = Rc::new(RefCell::new(Self {
            x: (0..3).map(|_| 0_f64).collect::<Box<[f64]>>(),
        }));
        let this: Ptr<netgen_Vec_3__double_> = __this.as_pointer();
        array_elem!(this, x, 0).write(ax);
        array_elem!(this, x, 1).write(ay);
        array_elem!(this, x, 2).write(az);
        Rc::try_unwrap(__this).ok().unwrap().into_inner()
    }
}
impl Default for netgen_Vec_3__double_ {
    fn default() -> Self {
        { netgen_Vec_3__double_::new_1() }
    }
}
#[derive(Clone, Record, ByteRepr, VaArg, FnPtrArg)]
#[byte_size(24)]
pub struct netgen_Point_3__double_ {
    #[offset(0)]
    #[byte_size(24)]
    x: Box<[f64]>,
}
impl netgen_Point_3__double_ {
    pub fn new_1() -> Self {
        let __this: netgen_Point_3__double_ = Self {
            x: (0..3).map(|_| 0_f64).collect::<Box<[f64]>>(),
        };
        __this
    }
    pub fn new_2(mut ax: f64, mut ay: f64, mut az: f64) -> Self {
        let __this: Value<netgen_Point_3__double_> = Rc::new(RefCell::new(Self {
            x: (0..3).map(|_| 0_f64).collect::<Box<[f64]>>(),
        }));
        let this: Ptr<netgen_Point_3__double_> = __this.as_pointer();
        array_elem!(this, x, 0).write(ax);
        array_elem!(this, x, 1).write(ay);
        array_elem!(this, x, 2).write(az);
        Rc::try_unwrap(__this).ok().unwrap().into_inner()
    }
}
impl Default for netgen_Point_3__double_ {
    fn default() -> Self {
        { netgen_Point_3__double_::new_1() }
    }
}
#[derive(Clone, Record, ByteRepr, VaArg, FnPtrArg)]
#[byte_size(72)]
pub struct netgen_Mat_3__3__double_ {
    #[offset(0)]
    #[byte_size(72)]
    x: Box<[f64]>,
}
impl netgen_Mat_3__3__double_ {
    pub fn new() -> Self {
        let __this: netgen_Mat_3__3__double_ = Self {
            x: (0..9).map(|_| 0_f64).collect::<Box<[f64]>>(),
        };
        __this
    }
}
impl Default for netgen_Mat_3__3__double_ {
    fn default() -> Self {
        { netgen_Mat_3__3__double_::new() }
    }
}
pub fn operator_add_0(a: netgen_Vec_3__double_, b: netgen_Vec_3__double_) -> netgen_Vec_3__double_ {
    let a: Value<netgen_Vec_3__double_> = Rc::new(RefCell::new(a));
    let b: Value<netgen_Vec_3__double_> = Rc::new(RefCell::new(b));
    let res: Value<netgen_Vec_3__double_> = Rc::new(RefCell::new(netgen_Vec_3__double_::new_1()));
    {
        let mut i: i32 = 0;
        'loop_: while (i < 3) {
            'for_body: {
                let __rhs =
                    ((({ netgen_Vec_3__double_Impl::operator_call_5(&a.as_pointer(), i) }).read())
                        + (({ netgen_Vec_3__double_Impl::operator_call_5(&b.as_pointer(), i) })
                            .read()));
                ({ netgen_Vec_3__double_Impl::operator_call_5(&res.as_pointer(), i) }).write(__rhs);
            }
            i.postfix_inc();
        }
    }
    return (*res.borrow()).clone();
}
pub fn operator_add_1(
    a: netgen_Point_3__double_,
    b: netgen_Vec_3__double_,
) -> netgen_Point_3__double_ {
    let a: Value<netgen_Point_3__double_> = Rc::new(RefCell::new(a));
    let b: Value<netgen_Vec_3__double_> = Rc::new(RefCell::new(b));
    let res: Value<netgen_Point_3__double_> =
        Rc::new(RefCell::new(netgen_Point_3__double_::new_1()));
    {
        let mut i: i32 = 0;
        'loop_: while (i < 3) {
            'for_body: {
                let __rhs =
                    ((({ netgen_Point_3__double_Impl::operator_call_4(&a.as_pointer(), i) })
                        .read())
                        + (({ netgen_Vec_3__double_Impl::operator_call_5(&b.as_pointer(), i) })
                            .read()));
                ({ netgen_Point_3__double_Impl::operator_call_4(&res.as_pointer(), i) })
                    .write(__rhs);
            }
            i.postfix_inc();
        }
    }
    return (*res.borrow()).clone();
}
pub fn operator_sub_2(
    a: netgen_Point_3__double_,
    b: netgen_Point_3__double_,
) -> netgen_Vec_3__double_ {
    let a: Value<netgen_Point_3__double_> = Rc::new(RefCell::new(a));
    let b: Value<netgen_Point_3__double_> = Rc::new(RefCell::new(b));
    let res: Value<netgen_Vec_3__double_> = Rc::new(RefCell::new(netgen_Vec_3__double_::new_1()));
    {
        let mut i: i32 = 0;
        'loop_: while (i < 3) {
            'for_body: {
                let __rhs =
                    ((({ netgen_Point_3__double_Impl::operator_call_4(&a.as_pointer(), i) })
                        .read())
                        - (({ netgen_Point_3__double_Impl::operator_call_4(&b.as_pointer(), i) })
                            .read()));
                ({ netgen_Vec_3__double_Impl::operator_call_5(&res.as_pointer(), i) }).write(__rhs);
            }
            i.postfix_inc();
        }
    }
    return (*res.borrow()).clone();
}
pub fn operator_mul_3(mut s: f64, b: netgen_Vec_3__double_) -> netgen_Vec_3__double_ {
    let b: Value<netgen_Vec_3__double_> = Rc::new(RefCell::new(b));
    let res: Value<netgen_Vec_3__double_> = Rc::new(RefCell::new(netgen_Vec_3__double_::new_1()));
    {
        let mut i: i32 = 0;
        'loop_: while (i < 3) {
            'for_body: {
                let __rhs = (s
                    * (({ netgen_Vec_3__double_Impl::operator_call_5(&b.as_pointer(), i) })
                        .read()));
                ({ netgen_Vec_3__double_Impl::operator_call_5(&res.as_pointer(), i) }).write(__rhs);
            }
            i.postfix_inc();
        }
    }
    return (*res.borrow()).clone();
}
pub fn operator_mul_4(a: netgen_Vec_3__double_, b: netgen_Vec_3__double_) -> f64 {
    let a: Value<netgen_Vec_3__double_> = Rc::new(RefCell::new(a));
    let b: Value<netgen_Vec_3__double_> = Rc::new(RefCell::new(b));
    let mut sum: f64 = 0_f64;
    {
        let mut i: i32 = 0;
        'loop_: while (i < 3) {
            'for_body: {
                sum += ((({ netgen_Vec_3__double_Impl::operator_call_5(&a.as_pointer(), i) })
                    .read())
                    * (({ netgen_Vec_3__double_Impl::operator_call_5(&b.as_pointer(), i) })
                        .read()));
            }
            i.postfix_inc();
        }
    }
    return sum;
}
pub fn Dist2_5(a: Ptr<netgen_Point_3__double_>, b: Ptr<netgen_Point_3__double_>) -> f64 {
    return ({
        netgen_Vec_3__double_Impl::Length2(
            &Rc::new(RefCell::new(
                ({
                    let _a: netgen_Point_3__double_ = (*a.upgrade().deref()).clone();
                    let _b: netgen_Point_3__double_ = (*b.upgrade().deref()).clone();
                    operator_sub_2(_a, _b)
                }),
            ))
            .as_pointer(),
        )
    });
}
pub fn Cross_6(v1: netgen_Vec_3__double_, v2: netgen_Vec_3__double_) -> netgen_Vec_3__double_ {
    let v1: Value<netgen_Vec_3__double_> = Rc::new(RefCell::new(v1));
    let v2: Value<netgen_Vec_3__double_> = Rc::new(RefCell::new(v2));
    return netgen_Vec_3__double_::new_2(
        {
            (((({ netgen_Vec_3__double_Impl::operator_call_5(&v1.as_pointer(), 1) }).read())
                * (({ netgen_Vec_3__double_Impl::operator_call_5(&v2.as_pointer(), 2) }).read()))
                - ((({ netgen_Vec_3__double_Impl::operator_call_5(&v1.as_pointer(), 2) }).read())
                    * (({ netgen_Vec_3__double_Impl::operator_call_5(&v2.as_pointer(), 1) })
                        .read())))
        },
        {
            (((({ netgen_Vec_3__double_Impl::operator_call_5(&v1.as_pointer(), 2) }).read())
                * (({ netgen_Vec_3__double_Impl::operator_call_5(&v2.as_pointer(), 0) }).read()))
                - ((({ netgen_Vec_3__double_Impl::operator_call_5(&v1.as_pointer(), 0) }).read())
                    * (({ netgen_Vec_3__double_Impl::operator_call_5(&v2.as_pointer(), 2) })
                        .read())))
        },
        {
            (((({ netgen_Vec_3__double_Impl::operator_call_5(&v1.as_pointer(), 0) }).read())
                * (({ netgen_Vec_3__double_Impl::operator_call_5(&v2.as_pointer(), 1) }).read()))
                - ((({ netgen_Vec_3__double_Impl::operator_call_5(&v1.as_pointer(), 1) }).read())
                    * (({ netgen_Vec_3__double_Impl::operator_call_5(&v2.as_pointer(), 0) })
                        .read())))
        },
    );
}
pub fn Det_7(m: Ptr<netgen_Mat_3__3__double_>) -> f64 {
    return ((((((((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 0, 0) }).read())
        * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 1, 1) }).read()))
        * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 2, 2) }).read()))
        + (((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 1, 0) }).read())
            * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 2, 1) }).read()))
            * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 0, 2) }).read())))
        + (((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 2, 0) }).read())
            * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 0, 1) }).read()))
            * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 1, 2) }).read())))
        - (((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 0, 0) }).read())
            * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 2, 1) }).read()))
            * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 1, 2) }).read())))
        - (((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 1, 0) }).read())
            * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 0, 1) }).read()))
            * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 2, 2) }).read())))
        - (((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 2, 0) }).read())
            * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 1, 1) }).read()))
            * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 0, 2) }).read())));
}
pub fn CalcInverse_8(m: Ptr<netgen_Mat_3__3__double_>, inv: Ptr<netgen_Mat_3__3__double_>) {
    let mut det: f64 = ({ Det_7((m).clone()) });
    if (det == 0_f64) {
        ({
            let _s: Value<f64> = Rc::new(RefCell::new(0_f64));
            netgen_Mat_3__3__double_Impl::operator_assign_2(&inv, _s.as_pointer())
        });
        return;
    }
    let mut idet: f64 = (1_f64 / det);
    ({ netgen_Mat_3__3__double_Impl::operator_call_3(&inv, 0, 0) }).write(
        ({ idet } * {
            (((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 1, 1) }).read())
                * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 2, 2) }).read()))
                - ((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 1, 2) }).read())
                    * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 2, 1) }).read())))
        }),
    );
    ({ netgen_Mat_3__3__double_Impl::operator_call_3(&inv, 1, 0) }).write(
        ({ -idet } * {
            (((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 1, 0) }).read())
                * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 2, 2) }).read()))
                - ((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 1, 2) }).read())
                    * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 2, 0) }).read())))
        }),
    );
    ({ netgen_Mat_3__3__double_Impl::operator_call_3(&inv, 2, 0) }).write(
        ({ idet } * {
            (((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 1, 0) }).read())
                * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 2, 1) }).read()))
                - ((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 1, 1) }).read())
                    * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 2, 0) }).read())))
        }),
    );
    ({ netgen_Mat_3__3__double_Impl::operator_call_3(&inv, 0, 1) }).write(
        ({ -idet } * {
            (((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 0, 1) }).read())
                * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 2, 2) }).read()))
                - ((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 0, 2) }).read())
                    * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 2, 1) }).read())))
        }),
    );
    ({ netgen_Mat_3__3__double_Impl::operator_call_3(&inv, 1, 1) }).write(
        ({ idet } * {
            (((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 0, 0) }).read())
                * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 2, 2) }).read()))
                - ((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 0, 2) }).read())
                    * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 2, 0) }).read())))
        }),
    );
    ({ netgen_Mat_3__3__double_Impl::operator_call_3(&inv, 2, 1) }).write(
        ({ -idet } * {
            (((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 0, 0) }).read())
                * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 2, 1) }).read()))
                - ((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 0, 1) }).read())
                    * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 2, 0) }).read())))
        }),
    );
    ({ netgen_Mat_3__3__double_Impl::operator_call_3(&inv, 0, 2) }).write(
        ({ idet } * {
            (((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 0, 1) }).read())
                * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 1, 2) }).read()))
                - ((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 0, 2) }).read())
                    * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 1, 1) }).read())))
        }),
    );
    ({ netgen_Mat_3__3__double_Impl::operator_call_3(&inv, 1, 2) }).write(
        ({ -idet } * {
            (((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 0, 0) }).read())
                * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 1, 2) }).read()))
                - ((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 0, 2) }).read())
                    * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 1, 0) }).read())))
        }),
    );
    ({ netgen_Mat_3__3__double_Impl::operator_call_3(&inv, 2, 2) }).write(
        ({ idet } * {
            (((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 0, 0) }).read())
                * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 1, 1) }).read()))
                - ((({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 0, 1) }).read())
                    * (({ netgen_Mat_3__3__double_Impl::operator_call_4(&m, 1, 0) }).read())))
        }),
    );
}
pub fn Fastatan2_9(mut x: f64, mut y: f64) -> f64 {
    if (y > 0_f64) {
        if (x > 0_f64) {
            return (y / (x + y));
        } else {
            return (1_f64 - (x / (y - x)));
        }
    } else if (y < 0_f64) {
        if (x < 0_f64) {
            return (2_f64 + (y / (x + y)));
        } else {
            return (3_f64 - (x / (y - x)));
        }
    } else {
        if (x >= 0_f64) {
            return 0_f64;
        } else {
            return 2_f64;
        }
    }
    panic!("ub: non-void function does not return a value")
}
pub fn CalcTriangleCenter_10(
    p1: Ptr<netgen_Point_3__double_>,
    p2: Ptr<netgen_Point_3__double_>,
    p3: Ptr<netgen_Point_3__double_>,
) -> netgen_Point_3__double_ {
    let mut a: netgen_Vec_3__double_ = ({
        let _a: netgen_Point_3__double_ = (*p2.upgrade().deref()).clone();
        let _b: netgen_Point_3__double_ = (*p1.upgrade().deref()).clone();
        operator_sub_2(_a, _b)
    });
    let mut b: netgen_Vec_3__double_ = ({
        let _a: netgen_Point_3__double_ = (*p3.upgrade().deref()).clone();
        let _b: netgen_Point_3__double_ = (*p1.upgrade().deref()).clone();
        operator_sub_2(_a, _b)
    });
    let mut n: netgen_Vec_3__double_ = ({ Cross_6((a).clone(), (b).clone()) });
    let mut nn: f64 = ({
        let _a: netgen_Vec_3__double_ = (n).clone();
        let _b: netgen_Vec_3__double_ = (n).clone();
        operator_mul_4(_a, _b)
    });
    if (nn == 0_f64) {
        return (*p1.upgrade().deref()).clone();
    }
    let mut r: netgen_Vec_3__double_ = ({
        let _s: f64 = (1_f64 / (2_f64 * nn));
        operator_mul_3(
            _s,
            ({
                let _a: netgen_Vec_3__double_ = ({
                    let _s: f64 = ({
                        let _a: netgen_Vec_3__double_ = (b).clone();
                        let _b: netgen_Vec_3__double_ = (b).clone();
                        operator_mul_4(_a, _b)
                    });
                    operator_mul_3(_s, ({ Cross_6((n).clone(), (a).clone()) }))
                });
                let _b: netgen_Vec_3__double_ = ({
                    let _s: f64 = ({
                        let _a: netgen_Vec_3__double_ = (a).clone();
                        let _b: netgen_Vec_3__double_ = (a).clone();
                        operator_mul_4(_a, _b)
                    });
                    operator_mul_3(_s, ({ Cross_6((b).clone(), (n).clone()) }))
                });
                operator_add_0(_a, _b)
            }),
        )
    });
    return ({
        let _a: netgen_Point_3__double_ = (*p1.upgrade().deref()).clone();
        let _b: netgen_Vec_3__double_ = r;
        operator_add_1(_a, _b)
    });
}
thread_local!(
    pub static seed_11: Value<u32> = Rc::new(RefCell::new(12345_u32));
);
pub fn rnd_12() -> f64 {
    seed_11.with(|rc| {
        *rc.borrow_mut() = {
            ((seed_11.with(|rc| *rc.borrow())).wrapping_mul((1103515245_u32 as u32)))
                .wrapping_add((12345_u32 as u32))
        }
    });
    return ((((seed_11.with(|rc| *rc.borrow()) >> 8) & 65535_u32) as f64) / 65536_f64);
}
pub fn main() {
    __cpp2rust_init_globals();
    libcc2rs::cpp2rust_exit(main_0());
}
fn main_0() -> i32 {
    let mut checksum: f64 = 0_f64;
    let mut N: i32 = 2000000;
    {
        let mut k: i32 = 0;
        'loop_: while (k < N) {
            'for_body: {
                let p1: Value<netgen_Point_3__double_> = Rc::new(RefCell::new(
                    netgen_Point_3__double_::new_2({ ({ rnd_12() }) }, { ({ rnd_12() }) }, {
                        ({ rnd_12() })
                    }),
                ));
                let p2: Value<netgen_Point_3__double_> = Rc::new(RefCell::new(
                    netgen_Point_3__double_::new_2({ ({ rnd_12() }) }, { ({ rnd_12() }) }, {
                        ({ rnd_12() })
                    }),
                ));
                let p3: Value<netgen_Point_3__double_> = Rc::new(RefCell::new(
                    netgen_Point_3__double_::new_2({ ({ rnd_12() }) }, { ({ rnd_12() }) }, {
                        ({ rnd_12() })
                    }),
                ));
                let c: Value<netgen_Point_3__double_> = Rc::new(RefCell::new(
                    ({ CalcTriangleCenter_10(p1.as_pointer(), p2.as_pointer(), p3.as_pointer()) }),
                ));
                checksum += (({ Dist2_5(c.as_pointer(), p1.as_pointer()) }) * 1e-06_f64);
                let m: Value<netgen_Mat_3__3__double_> =
                    Rc::new(RefCell::new(netgen_Mat_3__3__double_::new()));
                let inv: Value<netgen_Mat_3__3__double_> =
                    Rc::new(RefCell::new(netgen_Mat_3__3__double_::new()));
                {
                    let mut i: i32 = 0;
                    'loop_: while (i < 3) {
                        'for_body: {
                            {
                                let mut j: i32 = 0;
                                'loop_: while (j < 3) {
                                    'for_body: {
                                        let __rhs = (({ rnd_12() })
                                            + (if (i == j) { 1_f64 } else { 0_f64 }));
                                        ({
                                            netgen_Mat_3__3__double_Impl::operator_call_3(
                                                &m.as_pointer(),
                                                i,
                                                j,
                                            )
                                        })
                                        .write(__rhs);
                                    }
                                    j.postfix_inc();
                                }
                            }
                        }
                        i.postfix_inc();
                    }
                }
                ({ CalcInverse_8(m.as_pointer(), inv.as_pointer()) });
                checksum += ((({
                    netgen_Mat_3__3__double_Impl::operator_call_3(&inv.as_pointer(), 0, 0)
                })
                .read())
                    + ({ Det_7(m.as_pointer()) }));
                let v: Value<netgen_Vec_3__double_> =
                    Rc::new(RefCell::new(netgen_Vec_3__double_::new_2(
                        { (({ rnd_12() }) - 0.5_f64) },
                        { (({ rnd_12() }) - 0.5_f64) },
                        { (({ rnd_12() }) - 0.5_f64) },
                    )));
                ({ netgen_Vec_3__double_Impl::Normalize(&v.as_pointer()) });
                checksum += ({
                    let _x: f64 =
                        (({ netgen_Vec_3__double_Impl::operator_call_5(&v.as_pointer(), 0) })
                            .read());
                    let _y: f64 =
                        (({ netgen_Vec_3__double_Impl::operator_call_5(&v.as_pointer(), 1) })
                            .read());
                    Fastatan2_9(_x, _y)
                });
            }
            k.postfix_inc();
        }
    }
    printf!(b"checksum = %.10f\n", checksum);
    return 0;
}
pub trait netgen_Mat_3__3__double_Impl {
    fn operator_assign_2(&self, s: Ptr<f64>) -> Ptr<netgen_Mat_3__3__double_>;
    fn operator_call_3(&self, i: i32, j: i32) -> Ptr<f64>;
    fn operator_call_4(&self, i: i32, j: i32) -> Ptr<f64>;
}
impl netgen_Mat_3__3__double_Impl for Ptr<netgen_Mat_3__3__double_> {
    fn operator_assign_2(&self, s: Ptr<f64>) -> Ptr<netgen_Mat_3__3__double_> {
        {
            let mut i: i32 = 0;
            'loop_: while (i < (3 * 3)) {
                'for_body: {
                    array_elem!((*self), x, i).write({ (s.read()) });
                }
                i.postfix_inc();
            }
        }
        return (*self).clone();
    }
    fn operator_call_3(&self, mut i: i32, mut j: i32) -> Ptr<f64> {
        return array_field_ptr!((*self), x).offset(((i * 3) + j) as isize);
    }
    fn operator_call_4(&self, mut i: i32, mut j: i32) -> Ptr<f64> {
        return array_field_ptr!((*self), x).offset(((i * 3) + j) as isize);
    }
}
pub trait netgen_Point_3__double_Impl {
    fn operator_call_4(&self, i: i32) -> Ptr<f64>;
    fn operator_call_5(&self, mut i: i32) -> Ptr<f64> {
        unimplemented!()
    }
}
impl netgen_Point_3__double_Impl for Ptr<netgen_Point_3__double_> {
    fn operator_call_4(&self, mut i: i32) -> Ptr<f64> {
        return array_field_ptr!((*self), x).offset((i) as isize);
    }
}
pub trait netgen_Vec_3__double_Impl {
    fn operator_call_5(&self, i: i32) -> Ptr<f64>;
    fn operator_call_6(&self, mut i: i32) -> Ptr<f64> {
        unimplemented!()
    }
    fn Length2(&self) -> f64;
    fn Length(&self) -> f64;
    fn Normalize(&self) -> Ptr<netgen_Vec_3__double_>;
}
impl netgen_Vec_3__double_Impl for Ptr<netgen_Vec_3__double_> {
    fn operator_call_5(&self, mut i: i32) -> Ptr<f64> {
        return array_field_ptr!((*self), x).offset((i) as isize);
    }
    fn Length2(&self) -> f64 {
        let mut l: f64 = 0_f64;
        {
            let mut i: i32 = 0;
            'loop_: while (i < 3) {
                'for_body: {
                    l +=
                        ((array_elem!((*self), x, i).read()) * (array_elem!((*self), x, i).read()));
                }
                i.postfix_inc();
            }
        }
        return l;
    }
    fn Length(&self) -> f64 {
        return ({ netgen_Vec_3__double_Impl::Length2(self) }).sqrt();
    }
    fn Normalize(&self) -> Ptr<netgen_Vec_3__double_> {
        let mut l: f64 = ({ netgen_Vec_3__double_Impl::Length(self) });
        if (l != 0_f64) {
            {
                let mut i: i32 = 0;
                'loop_: while (i < 3) {
                    'for_body: {
                        {
                            let __rhs = l;
                            array_elem!((*self), x, i).with_mut(|__v| *__v = *__v / __rhs)
                        };
                    }
                    i.postfix_inc();
                }
            }
        }
        return (*self).clone();
    }
}
pub fn __cpp2rust_init_globals() {
    let _ = seed_11.with(|_| ());
}
