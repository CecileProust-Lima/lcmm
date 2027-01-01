!==========================================================
!
!      Program for estimating linear mixed models
!         with a mixture of distribution for
!                  the random effects
!
!        Cecile Proust, Helene Jacqmin-Gadda
!
!
!       Corresponding author :
!       C cile Proust, INSERM U897, ISPED,
!       146  rue L\'eo Saignat,
!       33076 Bordeaux cedex, France.
!       Tel: (33) 5 57 57 45 79; Fax: (33) 5 56 24 00 81;
!       e-mail : cecile.proust@isped.u-bordeaux2.fr
!
!                                        10/12/08
!===========================================================
!
!
!--------- MAIN VARIABLES  ---------------------------------
!
! nv : number of covariates in the model
! ng : number of components in the model
! ns : number of units
! Numero(i) : identification number of unit i
! Y(i,j) : dependent variable for unit i at time j
! X(i,j,k) : covariate k for unit i at time j
! idea(k) : indicator of random effect on covariate k :
!                =0 if no random effect
!                =1 if random effect
! idg(k) : indicator of mixture on covariate k :
!                =0 if no effect
!                =1 if overall effect
!                =2 if class-specific effect
! idprob(k) : indicator that covariate k is in the class-membership model :
!                =0 if no effect
!                =1 if overall effect
!                =2 if class-specific effect
! idiag : indicator of the random-effect covariance matrix
!         structure
!                =0 if unstructured matrix
!                =1 if diagonal matrix
!
! maxiter : number of iteration
!
!
!c --------- REMARKS ---------------------------------------
!
! Transformation for the covariance matrix V : Cholesky matrix U
!     => V=U'U
!
! multinomial logistic model for class probabilities
!
!Algorithm of optimisation : modified Marquardt
!(if the loglikelihood at iteration k is not improved
!then the step for the update is modified to ensure
!that the loglikelihood is improved)
!
!
!----------- PROGRAM COMPOSITION --------------------------
!
!    - SUBOURTINE HETMIXLIN
!    - function FUNCPA
!    - subroutine POSTPROB
!
!----------------------------------------------------------





      module commun

      implicit none
      integer,save ::ns,ng,nv,idiag,ncssg,nvc,nea,ncg,nwg,ncor
      integer,save ::nprob,maxmes,nobs,npmtot
      double precision,dimension(:),allocatable,save::Y
      double precision,dimension(:,:),allocatable,save ::X
      integer,dimension(:),allocatable,save ::idea,idg,idprob,idcor
      integer,dimension(:),allocatable,save :: nmes,prior
      double precision,dimension(:,:),allocatable,save ::pprior
      integer,dimension(:),allocatable,save::fix
      double precision,dimension(:),allocatable,save::bfix
      contains

      subroutine class_weights(i,first,b,logprob,weight)
        integer, intent(in) :: i,first
        double precision, intent(in) :: b(*)
        double precision, intent(out) :: logprob(ng),weight(ng)
        integer :: k,offset

        logprob=0.d0
        if (prior(i).ne.0) then
           weight=0.d0
           weight(prior(i))=1.d0
           return
        end if
        weight=pprior(i,:)
        if (nprob.eq.0) return
        offset=0
        do k=1,nv
           if (idprob(k).eq.0) cycle
           logprob(1:ng-1)=logprob(1:ng-1)+X(first,k)*b(offset+1:offset+ng-1)
           offset=offset+ng-1
        end do
        logprob=logprob-maxval(logprob)
        logprob=logprob-log(sum(exp(logprob)))
      end subroutine class_weights

      subroutine normalize_mixture(logmass,weight,logtotal,ok)
        double precision, intent(in) :: logmass(:)
        double precision, intent(inout) :: weight(:)
        double precision, intent(out) :: logtotal
        logical, intent(out) :: ok
        double precision :: peak,total

        ! Excluded classes must not set the scale of the remaining densities.
        peak=maxval(logmass,mask=weight.ne.0.d0)
        where (weight.ne.0.d0) weight=weight*exp(logmass-peak)
        total=sum(weight)
        ok=total.gt.0.d0
        if (.not.ok) return
        weight=weight/total
        logtotal=peak+log(total)
      end subroutine normalize_mixture

      end module commun




!*************************************************************




!-----------------------------------------------------------
!                       FUNCPA
!------------------------------------------------------------


      double precision function funcpa(b,npm,id,thi,jd,thj)

      use commun
!      use optim

      IMPLICIT NONE

      integer ::i,j,k,l,m,g,l2,m2,id,jd,npm,nef,it,j1,j2
      integer ::ier,nmoins,kk
      double precision,dimension(maxmes,nea) ::Z,P
      double precision,dimension(maxmes,nv) ::X00,X2
      double precision,dimension(ng) ::logprob
      double precision,dimension(nea,nea) ::Ut,Ut1
      double precision,dimension(maxmes,maxmes) ::Corr
      double precision,dimension(npm) :: b
      double precision,dimension(npmtot) :: b1
      double precision,dimension(maxmes*(maxmes+1)/2) ::Vi
      double precision,dimension(nv) :: b0,b2
      double precision :: vrais,eps,det
      double precision ::thi,thj,correction,increment,updated
      double precision ::Y4,logtotal
      logical ::valid
      double precision,dimension(maxmes) :: mu,Y1,Y2,tcor
      double precision,dimension(ng) :: pi

      b1=0.d0
      eps=1.D-20
      l=0
      m=0
      do k=1,npmtot
         if(fix(k).eq.0) then
            l=l+1
            b1(k)=b(l)
            if(id.eq.l) b1(k)=b1(k)+thi
            if(jd.eq.l) b1(k)=b1(k)+thj
         end if
         if(fix(k).eq.1) then
            m=m+1
            b1(k)=bfix(m)
         end if
      end do


      
     ! write(*,*)'npm',npm,ncor
      !write(*,*)'b1',b1

!c----------- rappel des parametres utilises ---------

      nef=nprob+ncssg+ncg*ng

      Ut=0.d0
      If (idiag.eq.1) then
         do j=1,nea
            do k=1,nea
               if (j.eq.k) then
                  Ut(j,k)=b1(nef+j)
               else
                  Ut(j,k)=0.d0
               end if
            end do
         end do
      end if

      If (idiag.eq.0) then
         do j=1,nea
            do k=1,j
               Ut(j,k)=b1(nef+k+j*(+j-1)/2)
            end do
         end do
      end if

!----------- boucle sur les individus -------------
       kk=0
       vrais=0.d0
       correction=0.d0
       it=0
       do i=1,ns

!          write(*,*)'i',i,vrais

!-------- creation de Vi = ZiGZi'+Ri+se*seIni ----------

!creation de Zi

         Z=0.d0
         l=0
         do k=1,nv
            if (idea(k).eq.1) then
               l=l+1
               do j=1,nmes(i)
                 Z(j,l)=dble(X(it+j,k))
               end do
           end if
        end do
        
        !matrice Ci=Ri+s2*I
        
        Corr=0.d0
        tcor=0.d0
        if (ncor.gt.0) then
           do k=1,nv
              if (idcor(k).eq.1) then
                 do j=1,nmes(i)
                    tcor(j) = X(it+j,k)
                 end do
              end if
           end do
         end if
         do j1=1,nmes(i)
            do j2=1,nmes(i)
               if (j1.eq.j2) Corr(j1,j2) = b1(npmtot)*b1(npmtot)
               if (ncor.eq.1) then 
                  Corr(j1,j2) = Corr(j1,j2)+b1(nef+nvc+nwg+ncor)*b1(nef+nvc+nwg+ncor)*min(tcor(j1),tcor(j2))
               else if (ncor.eq.2) then
                  Corr(j1,j2) = Corr(j1,j2)+b1(nef+nvc+nwg+2)*b1(nef+nvc+nwg+2)*exp(-b1(nef+nvc+nwg+1)*abs(tcor(j1)-tcor(j2)))
               end if
            end do
         end do        

        !creation de  et Y1
        
        Y1=0.d0
        do j=1,nmes(i)
           kk=kk+1
           Y1(j)=dble(Y(kk))
        end do
        
!creation de P=Zi*Ut et V=P*P' que si non spec aux classes

         if (nwg.eq.0.OR.NG.EQ.1) then
            P=0.d0
            P=MATMUL(Z,Ut)
            call factor_mixed_covariance(P,Corr,maxmes,nea,nmes(i),Vi,eps,ier,det)
            if (ier.eq.-1) then
               funcpa=-1.d9
               goto 654
            end if
         end if
!     debut du calcul de la vraisemblance

       if (ng.eq.1) vrais=vrais-nmes(i)*dlog(dble(2*3.14159265))


! contribution individuelle a la vraisemblance

! cas 1 : ng=1

       if (ng.eq.1) then

            vrais=vrais-det
            b0=0.d0
            l=0
            X00=0.d0
            do k=1,nv
               if (idg(k).ne.0) then
                  l=l+1
                  do j=1,nmes(i)
                        X00(j,l)=dble(X(it+j,k))
                  end do
                  b0(l)=b1(nprob+l)
                end if
            end do

            mu=0.d0
            y2=0.d0
            mu=matmul(X00,b0)
            Y2=Y1-mu
            call mahalanobis_squared(Vi,nmes(i),Y2,Y4)


            vrais=vrais-Y4

! cas 2 :  ng>1  composantes
         else
            call class_weights(i,it+1,b1,logprob,pi)

! creation des vecteurs de variables explicatives
            l=0
            m=0
            X00=0.d0
            X2=0.d0
            do k=1,nv
               if (idg(k).eq.2) then
                  l=l+1
                  do j=1,nmes(i)
                        X2(j,l)=dble(X(it+j,k))
                  end do
               else if (idg(k).eq.1) then
                  m=m+1
                  do j=1,nmes(i)
                     X00(j,m)=dble(X(it+j,k))
                  end do
               end if
            end do

            b2=0.d0
            b0=0.d0
            do g=1,ng
               nmoins=0
               l2=0
               m2=0
               do k=1,nv
                  if (idg(k).eq.1) then
                     m2=m2+1
                     b0(m2)=b1(nprob+nmoins+1)
                     nmoins=nmoins+1
                  else if (idg(k).eq.2) then
                     l2=l2+1
                     b2(l2)=b1(nprob+nmoins+g)
                     nmoins=nmoins+ng
                  end if
               end do

! variance covariance si spec aux classes :

               Ut1=Ut
               if (nwg.ne.0) then
                  Ut1=0.d0
                  if (g.eq.ng) then
                     Ut1=Ut
                  else
                     Ut1=Ut*abs(b1(nef+nvc+g))
                  end if


                  P=0.d0
                  P=MATMUL(Z,Ut1)
                  call factor_mixed_covariance(P,Corr,maxmes,nea,nmes(i),Vi,eps,ier,det)
                  if (ier.eq.-1) then
                     funcpa=-1.d9
                     goto 654
                  end if
               end if

               mu=0.d0
               y2=0.d0
               mu=matmul(X00,b0)+matmul(X2,b2)
               Y2=Y1-mu
               call mahalanobis_squared(Vi,nmes(i),Y2,Y4)

               logprob(g)=logprob(g)-0.5d0*(det+Y4)
            end do
            call normalize_mixture(logprob,pi,logtotal,valid)
            if (.not.valid) then
               funcpa=-1.d9
               goto 654
            end if
            ! Compensate for small contributions when the cohort likelihood is large.
            increment=2.d0*logtotal-nmes(i)*log(dble(2*3.14159265))-correction
            updated=vrais+increment
            correction=(updated-vrais)-increment
            vrais=updated
         end if
         it=it+nmes(i)
      end do

! FIN BOUCLE SUJET

      funcpa=vrais/2.D0

 654  continue

      return

      end function funcpa


!------------------------------------------------------------
!                      POSTPROB
!------------------------------------------------------------

!-------------------------------------------------------------
!
!          Subroutine pour calculer les
!      probabilites a posteriori de suivre chacune
!      des composantes g pour chacun des sujets i
!
!                                 25/02/03
!-------------------------------------------------------------

      subroutine postprob(b,npm,PPI)


      use commun
!       use optim


      implicit none

      integer ::i,j,k,l,m,g,l2,m2,it,npm,nef,ier,nmoins,kk,j1,j2
      double precision,dimension(maxmes,nea) ::Z,P
      double precision,dimension(maxmes,nv) ::X0,X2
      double precision,dimension(ng) ::logprob
      double precision,dimension(nea,nea) ::Ut,Ut1
      double precision,dimension(maxmes,maxmes) ::Corr
      double precision,dimension(npm) :: b,b1
      double precision,dimension(maxmes*(maxmes+1)/2) ::Vi
      double precision,dimension(nv) :: b0,b2
      double precision :: eps,det
      double precision ::Y4,f
      double precision,dimension(ng) ::fi,pi
      logical ::valid
      double precision,dimension(ns,ng) ::PPI
      double precision,dimension(maxmes) :: mu,Y1,Y2,tcor



      eps=1.D-20

      PPI=0.D0

      do k=1,npm
         b1(k)=b(k)
      end do


!----------- rappel des parametres utilises ---------

      nef=nprob+ncssg+ncg*ng

      Ut=0.d0
      If (idiag.eq.1) then
         do j=1,nea
            do k=1,nea
               if (j.eq.k) then
                  Ut(j,k)=b1(nef+j)
               else
                  Ut(j,k)=0.d0
               end if
            end do
         end do
      end if

      If (idiag.eq.0) then
         do j=1,nea
            do k=1,j
               Ut(j,k)=b1(nef+k+j*(j-1)/2)
            end do
         end do
      end if


! ----------- boucle sur les individus -------------
      kk=0
        it=0
      do i=1,ns

! -------- creation de Vi = ZiGZi'+R+se*seIni ----------

! creation de Zi

         Z=0.d0
         l=0
         do k=1,nv
            if (idea(k).eq.1) then
               l=l+1
               do j=1,nmes(i)
                  Z(j,l)=dble(X(it+j,k))
               end do
            end if

         end do



! creation de Y1

                 Y1=0.d0
         do j=1,nmes(i)
             kk=kk+1
             Y1(j)=dble(Y(kk))
         end do
                 

        !matrice Ci=Ri+s2*I
        
        Corr=0.d0
        tcor=0.d0
        if (ncor.gt.0) then
           do k=1,nv
              if (idcor(k).eq.1) then
                 do j=1,nmes(i)
                    tcor(j) = X(it+j,k)
                 end do
              end if
           end do
         end if
         do j1=1,nmes(i)
            do j2=1,nmes(i)
               if (j1.eq.j2) Corr(j1,j2) = b1(npm)*b1(npm)
               if (ncor.eq.1) then 
                  Corr(j1,j2) = Corr(j1,j2)+b1(npm-1)*b1(npm-1)*min(tcor(j1),tcor(j2))
               else if (ncor.eq.2) then
                  Corr(j1,j2) = Corr(j1,j2)+b1(npm-1)*b1(npm-1)*exp(-b1(npm-2)*abs(tcor(j1)-tcor(j2)))
               end if
            end do
         end do  
                 

! creation de P=Zi*Ut et V=P*P' que si non spec aux classes

        if (nwg.eq.0) then
          P=0.d0
          P=MATMUL(Z,Ut)
          call factor_mixed_covariance(P,Corr,maxmes,nea,nmes(i),Vi,eps,ier,det)
          if (ier.eq.-1) then
             PPI=-1.d0
             goto 147
          end if
       end if

       call class_weights(i,it+1,b1,logprob,pi)

!     creation des vecteurs de variables explicatives
       l=0
       m=0
       X0=0.d0
       X2=0.d0
       do k=1,nv
          if (idg(k).eq.2) then
             l=l+1
             do j=1,nmes(i)
                X2(j,l)=dble(X(it+j,k))
             end do
          else if (idg(k).eq.1) then
             m=m+1
             do j=1,nmes(i)
                X0(j,m)=dble(X(it+j,k))
             end do
          end if
       end do


!     calcul de la vraisemblance par composante
       f=0.d0
       fi=0.d0
            b2=0.d0
            b0=0.d0
       do g=1,ng
          nmoins=0
          l2=0
          m2=0
          do k=1,nv
             if (idg(k).eq.1) then
                m2=m2+1
                b0(m2)=b1(nprob+nmoins+1)
                nmoins=nmoins+1
             else if (idg(k).eq.2) then
                l2=l2+1
                b2(l2)=b1(nprob+nmoins+g)
                nmoins=nmoins+ng
             end if
          end do

!     variance covariance si spec aux classes :

          if (nwg.ne.0) then
             Ut1=0.d0
             if (g.eq.ng) then
                Ut1=Ut
             else
                Ut1=Ut*abs(b1(nef+nvc+g))
             end if

             P=0.d0
             P=MATMUL(Z,Ut1)
             call factor_mixed_covariance(P,Corr,maxmes,nea,nmes(i),Vi,eps,ier,det)
             if (ier.eq.-1) then
                PPI=-1.d0
                goto 147
             end if
          end if

          mu=0.d0
          mu=matmul(X0,b0)+matmul(X2,b2)

          Y2=Y1-mu
          call mahalanobis_squared(Vi,nmes(i),Y2,Y4)
          fi(g)=logprob(g)-0.5d0*(det+Y4)
       end do
       call normalize_mixture(fi,pi,f,valid)
       if (.not.valid) then
          PPI=-1.d0
          goto 147
       end if
       PPI(i,:)=pi

       it=it+nmes(i)

      end do

 147  continue
      return

      end subroutine postprob

!------------------------------------------------------------
!                      RESIDUALS
!------------------------------------------------------------


      subroutine residuals(b1,npm,ppi,resid_m,pred_m_g,resid_ss, &
        pred_ss_g,pred_RE,var_RE)

      use commun
!      use optim

      implicit none
      integer ::i,j,k,l,m,g,l2,m2,jj,npm,nef,j1,j2
      integer ::ier,nmoins,nmes_cur,n2,nmoins2,kk
      double precision,dimension(maxmes,nea) ::Z,P
      double precision,dimension(maxmes,nv) ::X0,X2
      double precision,dimension(ng) ::logprob
      double precision,dimension(nea) :: err2
      double precision,dimension(nea,nea) ::Ut,Ut1,vre,vrecondY
      double precision,dimension(maxmes,maxmes) ::VC,Corr,VC1,SigmaE,CovDev
      double precision,dimension(npm) ::b1
      double precision,dimension(maxmes*(maxmes+1)/2) ::Vi
      double precision,dimension(nv) :: b0,b2,b3
      double precision :: eps,det
      double precision,dimension(nea,maxmes)::Valea,err3
      double precision,dimension(maxmes) :: mu,Y1,Y2,pred1,err1,tcor
      double precision,dimension(ng) :: pi
      double precision,dimension(nobs)::resid_m &
       ,pred_m,resid_ss,pred_ss
      double precision,dimension(nobs,ng)::     &
    pred_m_g,pred_ss_g
      double precision,dimension(ns,ng) ::PPI
      double precision,dimension(ns*nea*(1+ng))::pred_RE
      double precision,dimension(ns*nea*(nea+1)/2)::var_RE






      eps=1.D-20

!c----------- rappel des parametres utilises ---------

      nef=nprob+ncssg+ncg*ng



!      write(*,*)'nvc',nvc,'nea',nea,'nwg',nwg,'nef',nef
! creation de Ut, decomposition de cholesky pour G
      Ut=0.d0
      If (idiag.eq.1) then
         do j=1,nea
            do k=1,nea
               if (j.eq.k) then
                  Ut(j,k)=b1(nef+j)
               else
                  Ut(j,k)=0.d0
               end if
            end do
         end do
      end if

      If (idiag.eq.0) then
         do j=1,nea
            do k=1,j
               Ut(j,k)=b1(nef+k+j*(j-1)/2)
            end do
         end do
      end if

!         write(*,*)'Ut',Ut

! ----------- boucle sur les individus -------------

      resid_m=0.d0
      pred_m=0.d0
      pred_m_g=0.d0
      pred_ss=0.d0
      resid_ss=0.d0
      pred_ss_g=0.d0
      pred_re=0.d0
      var_re=0.d0
      nmes_cur=0
      kk=0
      do i=1,ns

! -------- creation de Vi = ZiGZi'+se*seIni ----------

! creation de Zi

         Z=0.d0
         l=0
         do k=1,nv
            if (idea(k).eq.1) then
               l=l+1
               do j=1,nmes(i)
                  Z(j,l)=dble(X(nmes_cur+j,k))
               end do
            end if

         end do

        !matrice Corr et sigmaE
        
        Corr=0.d0
        tcor=0.d0
        SigmaE=0.d0
        if (ncor.gt.0) then
           do k=1,nv
              if (idcor(k).eq.1) then
                 do j=1,nmes(i)
                    tcor(j) = X(nmes_cur+j,k)
                 end do
              end if
           end do
         end if
         do j1=1,nmes(i)
            do j2=1,nmes(i)
               if (j1.eq.j2) sigmaE(j1,j2) = b1(npm)*b1(npm)
               if (ncor.eq.1) then 
                  Corr(j1,j2) = Corr(j1,j2)+b1(npm-1)*b1(npm-1)*min(tcor(j1),tcor(j2))
               else if (ncor.eq.2) then
                  Corr(j1,j2) = Corr(j1,j2)+b1(npm-1)*b1(npm-1)*exp(-b1(npm-2)*abs(tcor(j1)-tcor(j2)))
               end if
            end do
         end do  

!     creation de Y1

         Y1=0.d0
         do j=1,nmes(i)
            kk=kk+1
            Y1(j)=dble(Y(kk))
         end do

!     creation de P=Zi*Ut et V=P*P' que si non spec aux classes


!     debut du calcul de la vraisemblance

!     cas 1 : ng=1

         if (ng.eq.1) then


            Valea=0.d0
            VC=0.d0
            P=0.d0
            Covdev=0.d0


            P=MATMUL(Z,Ut)
            Valea=MATMUL(Ut,transpose(P))
            VC=0.d0
            VC=MATMUL(P,transpose(P))+Corr+SigmaE
            CovDev = MATMUL(P,transpose(P))+Corr

!     Vi en vecteur

            jj=0
            do j=1,nmes(i)
               do k=j,nmes(i)
                  jj=j+k*(k-1)/2
                  Vi(jj)=VC(j,k)
               end do
            end do

            CALL DSINV(Vi,nmes(i),eps,ier,det)
            if (ier.eq.-1) then
               do j=1,nmes(i)
                  resid_m(nmes_cur+j)=9999.d0
                  pred_m(nmes_cur+j)=9999.d0
                  pred_m_g(nmes_cur+j,1)=9999.d0

                  resid_ss(nmes_cur+j)=9999.d0
                  pred_ss(nmes_cur+j)=9999.d0
                  pred_ss_g(nmes_cur+j,1)=9999.d0
               end do
               do k=1,nea
                  pred_RE((i-1)*nea+k)=9999.d0
               end do
               goto 654
            end if

!     retransformation du vecteur Vi en matrice :
            VC1=0.d0
            do j=1,nmes(i)
               do k=1,nmes(i)
                  if (k.ge.j) then
                     VC1(j,k)=Vi(j+k*(k-1)/2)
                  else
                     VC1(j,k)=Vi(k+j*(j-1)/2)
                  end if
               end do
            end do


            b0=0.d0
            l=0
            X0=0.d0
            do k=1,nv
               if (idg(k).ne.0) then
                  l=l+1
                  do j=1,nmes(i)
                     X0(j,l)=dble(X(nmes_cur+j,k))
                  end do
                  b0(l)=b1(nprob+l)
               end if
            end do

            mu=matmul(X0,b0)
            Y2=Y1-mu

            err1=0.d0
            err1=MATMUL(VC1,Y2)
            err2=0.d0
            err2=MATMUL(Valea,err1)
            pred1=0.d0
            pred1=mu+MATMUL(CovDev,err1)
            do j=1,nmes(i)
               resid_m(nmes_cur+j)=Y2(j)
               pred_m(nmes_cur+j)=mu(j)
               pred_m_g(nmes_cur+j,1)=mu(j)

               resid_ss(nmes_cur+j)=Y1(j)-pred1(j)
               pred_ss(nmes_cur+j)=pred1(j)
               pred_ss_g(nmes_cur+j,1)=pred_ss(nmes_cur+j)

            end do


            do k=1,nea
               pred_RE((i-1)*nea+k)=err2(k)
               pred_RE(ns*nea + (i-1)*nea + k)=err2(k)
            end do

            !! var_RE = Var(b/Yi) = B - BZ'V^(-1)ZB
            vre = 0.d0
            vre = MATMUL(Ut,transpose(Ut))
            err3 = 0.d0
            err3 = MATMUL(Valea,VC1)
            vrecondY = 0.d0
            vrecondY = vre - MATMUL(err3,transpose(Valea))

            jj=0
            do k=1,nea
               do j=1,k
                  jj = jj+1
                  var_RE((i-1)*nea*(nea+1)/2 + jj) = vrecondY(j,k)
               end do
            end do



!     cas 2 :  ng>1  composantes
         else

            call class_weights(i,nmes_cur+1,b1,logprob,pi)
            pi=pi*exp(logprob)

!     creation des vecteurs de variables explicatives
            l=0
            m=0
            X0=0.d0
            X2=0.d0
            do k=1,nv
               if (idg(k).eq.2) then
                  l=l+1
                  do j=1,nmes(i)
                     X2(j,l)=dble(X(nmes_cur+j,k))
                  end do
               else if (idg(k).eq.1) then
                  m=m+1
                  do j=1,nmes(i)
                     X0(j,m)=dble(X(nmes_cur+j,k))
                  end do
               end if
            end do


            do g=1,ng
               nmoins=0
               l2=0
               m2=0
               n2=0
               b0=0.d0
               b2=0.d0
               b3=0.d0
               nmoins2=0
               do k=1,nv
                  if (idg(k).eq.1) then
                     m2=m2+1
                     b0(m2)=b1(nprob+nmoins+1)
                     nmoins=nmoins+1
                  else if (idg(k).eq.2) then
                     l2=l2+1
                     b2(l2)=b1(nprob+nmoins+g)
                     nmoins=nmoins+ng
                  end if
                  IF (IDEA(k).EQ.1.and.idg(k).eq.1) THEN
                     n2=n2+1
                     b3(n2)=b1(nprob+nmoins2+1)
                     nmoins2=nmoins2+1
                  else if(IDEA(k).EQ.1.and.idg(k).eq.2) THEN
                     n2=n2+1
                     b3(n2)=b1(nprob+nmoins2+g)
                     nmoins2=nmoins2+1
                  end if
               end do

               mu=0.d0
               mu=matmul(X0,b0)+matmul(X2,b2)
                VC=0.d0
               P=0.d0
               Ut1=Ut
               if (nwg.ne.0) then
                  if (g.eq.ng) then
                     Ut1=Ut
                  else
                     Ut1=Ut*b1(nef+nvc+g)
                  end if
               end if
               P=0.d0
               Valea=0.d0
               VC=0.d0
               P=MATMUL(Z,Ut1)
               Valea=MATMUL(Ut1,transpose(P))
               VC=MATMUL(P,transpose(P))+Corr+SigmaE
               CovDev = MATMUL(P,transpose(P))+Corr


!     Vi en vecteur

               jj=0
               do j=1,nmes(i)
                  do k=j,nmes(i)
                     jj=j+k*(k-1)/2
                     Vi(jj)=VC(j,k)
                  end do
               end do
               CALL DSINV(Vi,nmes(i),eps,ier,det)
               if (ier.eq.-1) then
                  do j=1,nmes(i)
                     resid_m(nmes_cur+j)=9999.d0
                     pred_m(nmes_cur+j)=9999.d0

                     resid_ss(nmes_cur+j)=9999.d0
                     pred_ss(nmes_cur+j)=9999.d0
                     do l=1,ng
                        pred_ss_g(nmes_cur+j,l)=9999.d0
                        pred_m_g(nmes_cur+j,l)=9999.d0
                     end do
                  end do
                  do k=1,nea
                     pred_RE((i-1)*nea+k)=9999.d0
                     pred_RE(ns*nea + (i-1)*ng*nea + (g-1)*nea + k) = 9999.d0
                  end do
                  goto 654
               end if

!     retransformation du vecteur Vi en matrice :
               VC1=0.d0
               do j=1,nmes(i)
                  do k=1,nmes(i)
                     if (k.ge.j) then
                        VC1(j,k)=Vi(j+k*(k-1)/2)
                     else
                        VC1(j,k)=Vi(k+j*(j-1)/2)
                     end if
                  end do
               end do


               Y2=Y1-mu

               err1=0.d0
               err1=MATMUL(VC1,Y2)
               err2=0.d0
               err2=MATMUL(Valea,err1)
               pred1=0.d0
               pred1=mu+MATMUL(CovDev,err1)

               do j=1,nmes(i)
                  pred_m_g(nmes_cur+j,g)=mu(j)
                  pred_ss_g(nmes_cur+j,g)=pred1(j)

                  resid_ss(nmes_cur+j)=resid_ss(nmes_cur+j)  &
                 +ppi(i,g)*(Y1(j)-pred1(j))
                  pred_ss(nmes_cur+j)=pred_ss(nmes_cur+j)+ppi(i,g)   &
               *pred1(j)
                  pred_m(nmes_cur+j)=pred_m(nmes_cur+j)+pi(g)*mu(j)
                  resid_m(nmes_cur+j)=resid_m(nmes_cur+j)+pi(g)*(Y2(j))

               end do

               do k=1,nea
                  pred_RE((i-1)*nea+k)=pred_RE((i-1)*nea+k)+ppi(i,g)*  &
                       err2(k)
                  pred_RE(ns*nea + (i-1)*ng*nea + (g-1)*nea + k) = err2(k)
               end do

            end do

         end if

 654  continue

          nmes_cur=nmes_cur+nmes(i)
       enddo

! FIN BOUCLE SUJET


      end subroutine residuals









      subroutine loglikhlme(Y0,X0,Prior0,pprior0,idprob0,idea0,idg0,idcor0  &
          ,ns0,ng0,nv0,nobs0,nea0,nmes0,idiag0,nwg0,ncor0   &
          ,npm0,b0,ppi0,resid_m0,resid_ss0 &
          ,pred_m_g0,pred_ss_g0,pred_RE,var_RE,fix0,nfix0,bfix0,estim0,loglik)

      use commun

      IMPLICIT NONE


        !D claration des variables en entree
      integer,intent(in):: nv0,nea0,nfix0,estim0
      integer, intent(in) :: ns0, ng0, nobs0, idiag0, nwg0, npm0,ncor0
      integer, dimension(nv0), intent(in) :: idea0,idg0,idprob0,idcor0
      integer, dimension(ns0), intent(in) :: nmes0,Prior0
      double precision, dimension(ns0*ng0), intent(in) :: pprior0
      double precision, dimension(nobs0), intent(in) :: Y0
      double precision, dimension(nobs0*nv0), intent(in) :: X0
      integer,dimension(npm0+nfix0),intent(in)::fix0
      double precision, dimension(nfix0), intent(in) :: bfix0
      double precision, dimension(npm0), intent(in) :: b0

        !D claration des variables en sortie
      double precision, intent(out) :: loglik
      double precision, dimension(ns0*ng0), intent(out) :: ppi0
      double precision, dimension(nobs0), intent(out) :: resid_m0
      double precision, dimension(nobs0), intent(out) :: resid_ss0
      double precision, dimension(nobs0*ng0), intent(out) :: pred_m_g0
      double precision, dimension(nobs0*ng0), intent(out) :: pred_ss_g0

        !Variables locales
      integer :: jtemp,nef,i,g,j,ij,k,ktemp,ig,nmestot,it,nbfix,k2
      integer::npmtot0,id,jd
      double precision::thi,thj
      double precision, dimension(ns0,ng0) :: PPI
      double precision, dimension(npm0+nfix0)::btot
      double precision, dimension(ns0*nea0*(1+ng0)), intent(out)::pred_RE
      double precision, dimension(ns0*nea0*(nea0+1)/2), intent(out)::var_RE
      double precision, dimension(nobs0) :: resid_m, resid_ss
      double precision, dimension(nobs0,ng0):: pred_m_g, pred_ss_g
      double precision,external::funcpa


      !write(*,*)'B',npm0,b
      !write(*,*)'ncor0',ncor0


      maxmes=0
      do i=1,ns0
         if (nmes0(i).gt.maxmes) then
            maxmes=nmes0(i)
         end if
      end do

      ! pas de H restreint pr hlme
         
      allocate(Y(ns0*maxmes),idprob(nv0),X(ns0*maxmes,nv0)    &
     ,idea(nv0),idg(nv0),nmes(ns0),prior(ns0),pprior(ns0,ng0),idcor(nv0))



      ppi0=1.d0
      resid_m0=0.d0
      resid_ss0=0.d0
      pred_m_g0=0.d0
      pred_ss_g0=0.d0
      pred_re=0.d0
      var_re=0.d0

!enrigstrement pour les modules
      ns=ns0
      ng=ng0
      nv=nv0
      nobs=nobs0
      if (nwg0.eq.0) then
         nwg=0
      else
         nwg=ng-1
      end if
      ncor=ncor0

      idiag=idiag0
      prior=0
      pprior=0.d0
      nmes=0
      Y=0.d0
      X=0.d0
      idprob=0
      idea=0
      idg=0
      idcor=0
      nmestot=0
      ktemp=0
      do k=1,nv
         idprob(k)=idprob0(k)
         idea(k)=idea0(k)
         idg(k)=idg0(k)
         idcor(k) = idcor0(k)
         jtemp=0
         it=0
         DO i=1,ns
            if (k.eq.1) then
               nmes(i)=nmes0(i)
               prior(i)=prior0(i)
               do j=1,nmes(i)
                  nmestot=nmestot+1
                  jtemp=jtemp+1
                  Y(jtemp)=Y0(jtemp)
               end do
               do g=1,ng                 
                  pprior(i,g)=pprior0((i-1)*ng+g)
               end do
            end if
            
            do j=1,nmes(i)
               ktemp=ktemp+1
               it=it+1
               X(it,k)=X0(ktemp)
            end do
         end do
      end do

      ! prm fixes
      npmtot0=npm0+nfix0
      allocate(fix(npmtot0))
      fix=0
      fix(1:npmtot0)=fix0(1:npmtot0)
      nbfix=sum(fix)
      if(nbfix.eq.0) then
         allocate(bfix(1))
      else
         allocate(bfix(nbfix))
      end if
      bfix(1:nbfix)=bfix0(1:nbfix)
      

!creation des parametres

      nea=nea0
      ncg=0
      ncssg=0
      nprob=0 !ng-1
      do k=1,nv
         if (idg(k).eq.1) then
            ncssg=ncssg+1      ! nb var. sans melange
         else if (idg(k).eq.2) then
            ncg=ncg+1      ! nb var. dans melange
         end if
         nprob=nprob+(idprob(k))*(ng-1)
      end do

      if((ng.eq.1.and.ncg.gt.0).or.(ng.eq.1.and.nprob.gt.0)) then
         go to 1589
      end if


! nb effets fixes = nb effets fixes sans melange
!                 + ng fois le nb de var dans melange


      if (idiag.eq.1) then
         nvc=nea
      else if(idiag.eq.0) then
         nvc=nea*(nea+1)/2
      end if

      nef=nprob+ncssg+ncg*ng
      npmtot=nef+nvc+nwg+ncor+1



        IF (estim0.eq.1) then

           id=0
           jd=0
           thi=0.d0
           thj=0.d0

           loglik=funcpa(b0,npm0,id,thi,jd,thj)

        else
           !  injecter le b estime dans btot
           btot=0.d0
           k=0
           k2=0
           do j=1,npmtot
              if(fix0(j).eq.0) then
                 k=k+1
                 btot(j)=b0(k)
              else
                 k2=k2+1
                 btot(j)=bfix0(k2)
              end if
           end do
                 

!probas posteriori
           if (ng.gt.1) then
                 call postprob(btot,npmtot,PPI)
            end if
                        
            call residuals(btot,npmtot,ppi,resid_m,pred_m_g,resid_ss  &
                ,pred_ss_g,pred_RE,var_RE)

            ig=0
            ij=0
            do i=1,ns
                if (ng.gt.1) then
                    do g=1,ng0
                        ig=ig+1
                        ppi0(ig)=PPI(i,g)
                    end do
                end if
               do j=1,nmes(i)
                  ij=ij+1
                  resid_ss0(ij)=resid_ss(ij)
                  resid_m0(ij)=resid_m(ij)
                  do g=1,ng0
                     pred_ss_g0(ij+nmestot*(g-1))=pred_ss_g(ij,g)
                     pred_m_g0(ij+nmestot*(g-1))=pred_m_g(ij,g)
                  end do
               end do
            end do

         
         end if


 1589 continue

      deallocate(Y,X,idprob,idea,idg,nmes,prior,pprior,idcor)
      deallocate(fix,bfix)

      return
      end subroutine loglikhlme


subroutine hlmederiv(ns,ng,nobs,nx,nz,nw,nl,blocks,m,visits,design,membership,prior,weights, &
                     beta,row,col,theta,score,information,status,ne,event)
  use commun, only: normalize_mixture
  implicit none
  integer, intent(in) :: ns,ng,nobs,nx,nz,nw,nl,blocks,m,ne
  double precision, intent(inout) :: event(ns,ng,0:*)
  integer, intent(in) :: visits(ns),prior(ns),beta(nx,ng),row(nl),col(nl)
  double precision, intent(in) :: design(nobs,1+nx+nz),membership(ns,nw),weights(ng,ns),theta(m)
  double precision, intent(out) :: score(m),information(m,m)
  integer, intent(out) :: status
  integer :: i,first,g,j,k,h,local_size,idx(nx+nl+1,ng)
  double precision :: lower(nz,nz,blocks),sigma

  status=0
  score=0.d0
  information=0.d0
  sigma=theta(m)
  local_size=nx+nl+1
  lower=0.d0
  do g=1,ng
     h=min(g,blocks)
     idx(1:nx,g)=beta(:,g)
     do j=1,nl
        k=m-1-(blocks-h+1)*nl+j
        idx(nx+j,g)=k
        lower(row(j),col(j),h)=theta(k)
     end do
     idx(local_size,g)=m
  end do

  first=1
  do i=1,ns
     call subject_derivatives(i,first,visits(i))
     if (status.ne.0) return
     first=first+visits(i)
  end do
  do j=1,m
     do k=1,j-1
        information(j,k)=information(k,j)
     end do
  end do

contains

  subroutine subject_derivatives(subject,start,n)
    integer, intent(in) :: subject,start,n
    integer :: a,b,c,d,r,s,t,u,v,group,block,ier,offset
    double precision :: white(n,1+nx+nz),p(n,nz),z(n,nz),x(n,nx),residual(n),packed(n*(n+1)/2)
    logical :: valid
    double precision :: logits(ng),prob(ng),post(ng),logdensity(ng),scores(m,ng),average(m)
    double precision :: curvature(local_size,local_size,ng),zr(nz),pr(nz),zz(nz,nz),zp(nz,nz),pp(nz,nz)
    double precision :: det,quad,normalizer,term,variance

    variance=sigma*sigma
    scores=0.d0
    logits=0.d0
    prob=0.d0
    if (prior(subject).ne.0) then
       prob(prior(subject))=1.d0
       post=prob
    else
       do a=1,nw
          do group=1,ng-1
             r=(a-1)*(ng-1)+group
             prob(group)=prob(group)+membership(subject,a)*theta(r)
          end do
       end do
       logits=prob-maxval(prob)
       prob=exp(logits)
       prob=prob/sum(prob)
       post=weights(:,subject)
       do a=1,nw
          do c=1,ng-1
             r=(a-1)*(ng-1)+c
             scores(r,:)=-membership(subject,a)*prob(c)
             scores(r,c)=scores(r,c)+membership(subject,a)
             do b=a,nw
                do d=1,ng-1
                   s=(b-1)*(ng-1)+d
                   if (s.lt.r) cycle
                   term=-prob(c)*prob(d)
                   if (c.eq.d) term=term+prob(c)
                   information(r,s)=information(r,s)+membership(subject,a)*membership(subject,b)*term
                end do
             end do
          end do
       end do
    end if

    do group=1,ng
       block=min(blocks,group)
       if (group.eq.1.or.blocks.gt.1) then
          ! Scaling L by sigma makes the shared covariance I + (Z L)(Z L)'.
          white=design(start:start+n-1,:)
          p=matmul(white(:,nx+2:),lower(:,:,block))
          offset=0
          do b=1,n
             do a=1,b
                packed(offset+a)=dot_product(p(a,:),p(b,:))
             end do
             offset=offset+b
             packed(offset)=packed(offset)+1.d0
          end do
          call factor_covariance(packed,n,1.d-20,ier,det)
          if (ier.lt.0) then
             status=1
             return
          end if
          do a=1,1+nx+nz
             call mahalanobis_squared(packed,n,white(:,a),term)
          end do
          x=white(:,2:nx+1)
          z=white(:,nx+2:)
          p=matmul(z,lower(:,:,block))
          zz=matmul(transpose(z),z)
          zp=matmul(transpose(z),p)
          pp=matmul(transpose(p),p)
          curvature(1:nx,1:nx,block)=matmul(transpose(x),x)/variance
       end if

       residual=white(:,1)-matmul(x,theta(beta(:,group)))
       quad=dot_product(residual,residual)/variance
       logdensity(group)=-0.5d0*(det+quad)
       zr=matmul(residual,z)
       pr=matmul(residual,p)
       scores(beta(:,group),group)=matmul(residual,x)/variance
       scores(m,group)=(quad-n)/sigma
       curvature(1:nx,local_size,group)=2.d0*scores(beta(:,group),group)/sigma
       curvature(local_size,local_size,group)=(3.d0*quad-n)/variance

       ! Each Cholesky parameter contributes a symmetric rank-two covariance derivative.
       do a=1,nl
          r=row(a)
          s=col(a)
          u=nx+a
          scores(idx(u,group),group)=zr(r)*pr(s)/variance-zp(r,s)
          curvature(u,local_size,group)=2.d0*zr(r)*pr(s)/(variance*sigma)
          curvature(1:nx,u,group)=matmul(z(:,r)*pr(s)+p(:,s)*zr(r),x)/variance
          do b=a,nl
             t=row(b)
             v=col(b)
             term=pp(s,v)
             if (s.eq.v) term=term-1.d0
             curvature(u,nx+b,group)=(zz(r,t)*pr(s)*pr(v)+zp(r,v)*pr(s)*zr(t) &
                  +zp(t,s)*zr(r)*pr(v)+term*zr(r)*zr(t))/variance-zz(r,t)*term-zp(r,v)*zp(t,s)
          end do
       end do
    end do

    ! Joint models need the covariance between the survival and longitudinal scores.
    if (ne.gt.0) then
       logdensity=logdensity+event(subject,:,0)
       r=nw*(ng-1)
       scores(r+1:r+ne,:)=transpose(event(subject,:,1:ne))
    end if
    call normalize_mixture(logdensity+logits,post,normalizer,valid)
    if (.not.valid) then
       status=1
       return
    end if
    if (ne.gt.0) event(subject,:,0)=post
    average=matmul(scores,post)
    score=score+average

    ! Observed information subtracts the conditional covariance of the class scores.
    do group=1,ng
       if (post(group).eq.0.d0) cycle
       do b=1,local_size
          s=idx(b,group)
          block=group
          if (b.le.nx) block=min(group,blocks)
          do a=1,b
             r=idx(a,group)
             information(r,s)=information(r,s)+post(group)*curvature(a,b,block)
          end do
       end do
       if (ng.eq.1) cycle
       scores(:,group)=scores(:,group)-average
       do b=1,m
          information(1:b,b)=information(1:b,b)-post(group)*scores(b,group)*scores(1:b,group)
       end do
    end do
  end subroutine subject_derivatives
end subroutine hlmederiv
