! bintree.f90 - chara - david gallina
!...............................................................................
! implementation of a binary tree.
!...............................................................................

module bintree
  use constants 
  use functions
  use potential
  implicit none 
  private 

! define node.

  type :: t_node
    double precision, allocatable :: x(:,:)               ! vector of state
    double precision :: e                                 ! energy of state
    integer, allocatable :: pos(:)                        ! position in list
    integer :: deg                                        ! degeneracy
    type(t_node), pointer :: left => null()               ! pointer to the left
    type(t_node), pointer :: right => null()              ! pointer to the right
  end type t_node 

! define tree.

  type :: t_tree 
    type(t_node), pointer :: root => null()               ! root of tree
    double precision :: dnrg, dvec                        ! difference criteria
    integer :: dims                                       ! number dimensions
  contains 
    procedure :: init
    procedure :: insert 
    procedure, private :: insert_rec
    procedure :: position 
    procedure, private :: position_rec
    procedure :: inorder 
    procedure, private :: inorder_rec
    procedure :: destroy 
    procedure, private :: destroy_rec
    procedure :: rebalance 
    procedure :: height 
    procedure, private :: height_rec
    final :: finalize 
  end type t_tree 

  public :: t_tree 

contains 

!...............................................................................
! subroutine to create tree.

  subroutine init(tree, dims, dnrg, dvec)
    class(t_tree) :: tree 
    integer, intent(in) :: dims 
    double precision, intent(in) :: dnrg, dvec

    tree%dims = dims 
    tree%dnrg = dnrg 
    tree%dvec = dvec 

    return 
  end subroutine init

! subroutine to insert a node into the tree. 

  subroutine insert(tree, x, e, pos)
    class(t_tree), intent(inout) :: tree
    double precision, intent(in) :: x(:), e 
    integer, intent(inout) :: pos

    call tree%insert_rec(tree%root, x, e, pos)

    return 
  end subroutine insert 

! helper routine.

  recursive subroutine insert_rec(tree, node, x, e, pos)
    class(t_tree), intent(inout) :: tree 
    type(t_node), pointer :: node
    double precision, intent(in) :: x(:), e 
    integer, intent(inout) :: pos 
    double precision, allocatable :: dtmp(:,:)
    integer, allocatable :: itmp(:)
    integer :: i 
    logical :: newdeg

! add new node.

    if (.not. associated(node)) then 
      allocate(node)
      allocate(node%x(1,tree%dims))
      allocate(node%pos(1))
      
      node%x(1,:) = x 
      node%e = e 
      node%pos(1) = pos 
      node%deg = 1
      
      nullify(node%left)
      nullify(node%left)
      return 
    endif 

! add to existing node.

    if (abs(e - node%e) .lt. tree%dnrg) then 
      newdeg = .true.
      do i=1,node%deg 
        if (potential_distance(x, node%x(i,:)) .lt. tree%dvec) then
          pos = node%pos(i)
          newdeg = .false.
          return
        endif 
      enddo 

      if (newdeg) then 
        allocate(dtmp(node%deg+1,tree%dims))
        allocate(itmp(node%deg+1))

        dtmp(1:node%deg,:) = node%x 
        dtmp(node%deg+1,:) = x 
        call move_alloc(dtmp, node%x)

        itmp(1:node%deg) = node%pos 
        itmp(node%deg+1) = pos 
        call move_alloc(itmp, node%pos)
        node%deg = node%deg + 1
      endif 
    elseif (abs(e - node%e) .gt. tree%dnrg) then 
      if (e .lt. node%e) then 
        call tree%insert_rec(node%left, x, e, pos)
      elseif (e .gt. node%e) then 
        call tree%insert_rec(node%right, x, e, pos)
      endif 
    endif

    return 
  end subroutine insert_rec 

!...............................................................................

  subroutine position(tree, x, e, pos)
    class(t_tree), intent(inout) :: tree 
    double precision, intent(in) :: x(:), e 
    integer, intent(out) :: pos 

    call tree%position_rec(tree%root, x, e, pos)

    return 
  end subroutine position

! helper fuction.

  recursive subroutine position_rec(tree, node, x, e, pos)
    class(t_tree), intent(inout) :: tree
    type(t_node), pointer :: node 
    double precision, intent(in) :: x(:), e 
    integer, intent(out) :: pos 
    integer :: i

    pos = -1
    if (.not. associated(node)) then 
      return 
    endif 

! add to existing node.

    if (abs(e - node%e) .lt. tree%dnrg) then 
      do i=1,node%deg 
        if (potential_distance(x, node%x(i,:)) .lt. tree%dvec) then
          pos = node%pos(i)
          return
        endif 
      enddo 
    elseif (abs(e - node%e) .gt. tree%dnrg) then 
      if (e .lt. node%e) then 
        call tree%position_rec(node%left, x, e, pos)
      elseif (e .gt. node%e) then 
        call tree%position_rec(node%right, x, e, pos)
      endif 
    endif

    return 
  end subroutine position_rec

!...............................................................................

  subroutine inorder(tree)
    class(t_tree), intent(in) :: tree 
    
    call tree%inorder_rec(tree%root)

    return 
  end subroutine inorder 

! helper function.

  recursive subroutine inorder_rec(tree, node)
    class(t_tree) :: tree 
    type(t_node), pointer :: node 

    if (.not. associated(node))then 
      return 
    endif 

    call tree%inorder_rec(node%left)
    print *,'NODE:', node%e, node%deg, node%pos 
    call tree%inorder_rec(node%right)
  
    return 
  end subroutine inorder_rec

!...............................................................................

  subroutine destroy(tree)
    class(t_tree), intent(inout) :: tree 
    
    call tree%destroy_rec(tree%root)

    return 
  end subroutine destroy 

! helper function.

  recursive subroutine destroy_rec(tree, node)
    class(t_tree) :: tree
    type(t_node), pointer :: node 

    if(.not. associated(node)) then 
      return 
    endif 

    call tree%destroy_rec(node%left)
    call tree%destroy_rec(node%right)

    deallocate(node)

    return 
  end subroutine destroy_rec

!...............................................................................

  subroutine finalize(tree)
    type(t_tree), intent(inout) :: tree 

    call tree%destroy()

  end subroutine finalize

!...............................................................................
    
  subroutine rebalance(tree)
    class(t_tree), intent(inout) :: tree
    type(t_node), target :: super
    type(t_node), pointer :: tail, rest, head
    integer :: n, m

    nullify(super%left) 
    nullify(super%right)
    
    super%pos = 0 
    super%deg = 0
    super%right => tree%root
    head => super

! 1) tree -> vine (right-leaning backbone)

    tail => head
    rest => tail%right
    n = 0
    do while (associated(rest))
      if (associated(rest%left)) then
        call rebalance_rotate_right(tail)
        rest => tail%right
      else
        n = n + 1
        tail => rest
        rest => rest%right
      endif
    enddo

! 2) vine -> balanced tree (compressions)

    m = 1
    do while (m .le. n + 1)
      m = 2*m
    end do
    m = m/2 - 1

    call compress(head, n - m)
    do while (m .gt. 1)
      m = m/2
      call compress(head, m)
    end do

    tree%root => super%right

    return 
  end subroutine rebalance
  
! helper routine.

  subroutine rebalance_rotate_right(parent)
    implicit none 
    type(t_node), pointer, intent(inout) :: parent 
    type(t_node), pointer :: a, b

    if (.not. associated(parent%right)) then 
      return
    endif
    a => parent%right
    if (.not. associated(a%left)) then 
      return
    endif
    b => a%left
    a%left  => b%right
    b%right => a
    parent%right => b
    
    return
  end subroutine rebalance_rotate_right

! helper routine.

  subroutine rebalance_rotate_left(parent)
    type(t_node), pointer, intent(inout) :: parent
    type(t_node), pointer :: a, b

    if (.not. associated(parent%right)) then 
      return
    endif 

    a => parent%right
    
    if (.not. associated(a%right)) then 
      return
    endif
    b => a%right
    a%right => b%left
    b%left  => a
    parent%right => b

    return
  end subroutine rebalance_rotate_left 

! helper routine.

  subroutine compress(parent, count)
    type(t_node), pointer, intent(inout) :: parent
    integer, intent(in) :: count
    integer :: j
    type(t_node), pointer :: p

    p => parent
    do j = 1, count
      if (.not. associated(p%right)) exit
      if (.not. associated(p%right%right)) exit
      call rebalance_rotate_left(p)
      p => p%right
    end do

    return
  end subroutine compress

  function height(tree) result(h)
    class(t_tree), intent(in) :: tree 
    integer :: h

    h = tree%height_rec(tree%root)

    return 
  end function height

  recursive function height_rec(tree, node) result(res)
    class(t_tree), intent(in) :: tree
    type(t_node), pointer :: node
    integer :: res

    if (.not. associated(node)) then
      res = 0
    else
      res = 1 + max(tree%height_rec(node%left), tree%height_rec(node%right))
    end if
  end function height_rec

end module bintree