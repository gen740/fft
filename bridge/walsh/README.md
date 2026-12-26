# Reordering Walsh axes in the 32-point FFT

## Changing which odd-side frequencies share a butterfly

In `mirror.py`, we change which frequencies come from the same butterfly before looking for pairs with matching rotation angles. On the odd side $H_2\otimes F_8$ of a 32-point transform, consider each Walsh row separately and set $c=1/\sqrt{2}$. Let $x,y$ be the inputs of the 4-point $V$ and $z,w$ the inputs of the 8-point $E$. Both $y,w$ include a factor of $i$. The four complex outputs are

$$
Y_1=x+y+c(z+w),\qquad Y_5=x+y-c(z+w),\qquad
Y_3=x-y+c(w-z),\qquad Y_7=x-y-c(w-z).
$$

First form $M_{\pm}=x\pm cz$ and $L_{\pm}=y\pm cw$. Then

$$
(Y_1,Y_7)=(M_++L_+,M_+-L_+),\qquad
(Y_5,Y_3)=(M_-+L_-,M_--L_-).
$$

The original pairs were 1 with 5 and 3 with 7. In the 32-point rotation, 1 with 7 and 3 with 5 give complementary angles, so each pair shares the same reduced ratio. The two pairs across both lanes yield four additional fusions. The following coefficients absorb the rotation scales. The existing fusion for 2 and 6 remains intact.

Both inputs of $M,L$ come from the last Walsh axis, preserving the number of two-stage fusions previously used for the $V,E$ pairs. The factor of $i$ in $\pm cw$ folds into a lane swap and sign choices.

The 32-point transform saves four operations across the two lanes. `check_slide.py` directly verifies every coefficient of this block against $H_2\otimes F_8$.
