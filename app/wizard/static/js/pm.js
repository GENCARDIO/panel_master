/* Small UI behaviours (modal, collapse, tabs, alert dismissal) on top of jQuery.
   Keeps the jQuery-style calls used by the page scripts, e.g. $('#id').modal('show'),
   and the data-toggle / data-dismiss attributes, without any CSS framework JS. */
(function ($) {
  'use strict';

  /* ---- Modal: $(el).modal('show' | 'hide' | 'toggle') -------------------- */
  $.fn.modal = function (action) {
    return this.each(function () {
      var $m = $(this);
      var open = $m.hasClass('flex');
      if (action === 'toggle') { action = open ? 'hide' : 'show'; }
      if (action === 'show' && !open) {
        $m.addClass('flex').attr('aria-hidden', 'false');
        $('body').addClass('overflow-hidden');
        $m.trigger('shown.bs.modal');
      } else if (action === 'hide' && open) {
        $m.removeClass('flex').attr('aria-hidden', 'true');
        if (!$('.pm-modal.flex').length) { $('body').removeClass('overflow-hidden'); }
        $m.trigger('hidden.bs.modal');
      }
    });
  };

  $(document).on('click', '[data-toggle="modal"]', function (e) {
    e.preventDefault();
    $($(this).data('target')).modal('show');
  });
  $(document).on('click', '[data-dismiss="modal"]', function () {
    $(this).closest('.pm-modal').modal('hide');
  });
  // click on the dark backdrop closes the modal; Escape too
  $(document).on('mousedown', '.pm-modal', function (e) {
    if (e.target === this && !$(this).is('[data-static]')) { $(this).modal('hide'); }
  });
  $(document).on('keydown', function (e) {
    if (e.key === 'Escape') { $('.pm-modal.flex').not('[data-static]').modal('hide'); }
  });

  /* ---- Collapse: data-toggle="collapse" + data-target / href ------------- */
  $(document).on('click', '[data-toggle="collapse"]', function (e) {
    e.preventDefault();
    var target = $(this).data('target') || $(this).attr('href');
    var $t = $(target).toggleClass('hidden');
    $(this).attr('aria-expanded', !$t.hasClass('hidden'));
  });

  /* ---- Tabs: data-toggle="tab" + href="#pane" ---------------------------- */
  $(document).on('click', '[data-toggle="tab"]', function (e) {
    e.preventDefault();
    var $tab = $(this);
    $tab.closest('[role="tablist"]').find('[data-toggle="tab"]').removeClass('is-active');
    $tab.addClass('is-active');
    var $pane = $($tab.attr('href'));
    $pane.siblings('[role="tabpanel"]').addClass('hidden');
    $pane.removeClass('hidden');
    // DataTables measure hidden tables as 0px wide
    if ($.fn.dataTable) { $.fn.dataTable.tables({ visible: true, api: true }).columns.adjust(); }
  });

  /* ---- Alerts ------------------------------------------------------------ */
  $(document).on('click', '[data-dismiss="alert"]', function () {
    $(this).closest('[role="alert"]').remove();
  });

  /* ---- File inputs: show the chosen file name ---------------------------- */
  $(document).on('change', 'input[type=file][data-label]', function () {
    var name = this.files && this.files.length ? this.files[0].name : '';
    $($(this).data('label')).text(name);
  });
})(jQuery);
